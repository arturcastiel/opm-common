// OpmTrace.hpp (deriv8): a symbolic double for tracing OPM's own C++ once, at development time.
//
// Sym carries a node of an expression graph and the node's value at the sample state. Running a templated OPM
// function on Sym (or on DenseAd::Evaluation<Sym, n>, which gives the derivatives in n seeded variables by OPM's own
// forward-mode rules) records the straight-line program the function executes at the sample:
//   - every run-time loop runs during the trace, so it is unrolled;
//   - every seed is a constant 0 or 1, and constant folding removes every operation on a derivative slot that is
//     structurally zero (x * 0, x + 0, 0 / x, x * 1, x / 1);
//   - identical operations on identical operands are one node (hash-consing): common subexpressions are shared;
//   - every comparison of non-constant values is recorded with its outcome at the sample (a "condition"); the emitted
//     code returns false where a condition does not hold, so the generated code applies exactly where the C++ takes
//     the traced path.
// emit() writes the program as plain C++ on doubles.
//
// Folding rules are exact in IEEE arithmetic for finite operands, up to the sign of a zero (x + 0 -> x, x * 0 -> 0).
// Values computed from non-finite operands are outside the traced path (the C++ throws or clamps there).
#ifndef OPM_DERIV8_TRACE_HPP
#define OPM_DERIV8_TRACE_HPP

#include <opm/material/common/MathToolbox.hpp>

#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <type_traits>
#include <utility>
#include <vector>

namespace Opm::Trace {

enum class Op : std::uint8_t { Const, Input, Add, Sub, Mul, Div, Neg, Exp, Log, Sqrt, PowC, Pow };
enum class Cmp : std::uint8_t { Lt, Le, Gt, Ge, Eq, Ne };

struct Node
{
    Op op;
    int a = -1;
    int b = -1;
    double c = 0.0;      // Const: the value; PowC: the exponent
    double v = 0.0;      // the value at the sample
    std::string name;    // Input: the C++ expression that reads it
};

struct Condition
{
    Cmp cmp;
    int a;
    int b;
    bool outcome;
};

class Graph
{
public:
    std::vector<Node> nodes;
    std::vector<Condition> conditions;

    int constant(double c)
    {
        std::uint64_t bits;
        std::memcpy(&bits, &c, sizeof bits);
        const auto it = constants_.find(bits);
        if (it != constants_.end()) {
            return it->second;
        }
        Node n{Op::Const, -1, -1, 0.0, 0.0, {}};
        n.c = c;
        n.v = c;
        nodes.push_back(n);
        return constants_[bits] = static_cast<int>(nodes.size()) - 1;
    }

    int input(const std::string& name, double v)
    {
        Node n{Op::Input, -1, -1, 0.0, 0.0, {}};
        n.v = v;
        n.name = name;
        nodes.push_back(n);
        return static_cast<int>(nodes.size()) - 1;
    }

    int make(Op op, int a, int b, double c, double v)
    {
        const Key key{op, a, b, bitsOf(c)};
        const auto it = memo_.find(key);
        if (it != memo_.end()) {
            return it->second;
        }
        Node n{op, a, b, c, v, {}};
        nodes.push_back(n);
        return memo_[key] = static_cast<int>(nodes.size()) - 1;
    }

    bool isConst(int id) const { return nodes[id].op == Op::Const; }
    double constValue(int id) const { return nodes[id].c; }

private:
    static std::uint64_t bitsOf(double c)
    {
        std::uint64_t bits;
        std::memcpy(&bits, &c, sizeof bits);
        return bits;
    }

    using Key = std::tuple<Op, int, int, std::uint64_t>;
    std::map<Key, int> memo_;
    std::map<std::uint64_t, int> constants_;
};

//! The graph the traced operations go to; set by a Tracing scope.
inline Graph*& currentGraph()
{
    static thread_local Graph* graph = nullptr;
    return graph;
}

inline Graph& graph()
{
    Graph* g = currentGraph();
    if (g == nullptr) {
        throw std::logic_error("Opm::Trace: an operation on a traced value outside a Tracing scope");
    }
    return *g;
}

//! A symbolic double: a constant (id < 0, a literal type, so OPM's constexpr constants work) or a graph node.
struct Sym
{
    int id = -1;
    double v = 0.0;

    constexpr Sym() = default;
    template <class T>
        requires std::is_arithmetic_v<T>
    constexpr Sym(T c) : id(-1), v(static_cast<double>(c)) {}
    Sym(int nodeId, double value, bool) : id(nodeId), v(value) {}

    bool isConstant() const { return id < 0 || graph().isConst(id); }
    double constant() const { return id < 0 ? v : graph().constValue(id); }
    bool isZero() const { return isConstant() && constant() == 0.0; }
    bool isOne() const { return isConstant() && constant() == 1.0; }
    int node() const { return id >= 0 ? id : graph().constant(v); }

    static Sym input(const std::string& name, double value)
    { return Sym(graph().input(name, value), value, true); }

    Sym& operator+=(const Sym& o) { return *this = *this + o; }
    Sym& operator-=(const Sym& o) { return *this = *this - o; }
    Sym& operator*=(const Sym& o) { return *this = *this * o; }
    Sym& operator/=(const Sym& o) { return *this = *this / o; }

    friend Sym operator+(const Sym& a, const Sym& b)
    {
        if (a.isConstant() && b.isConstant()) return Sym(a.constant() + b.constant());
        if (a.isZero()) return b;
        if (b.isZero()) return a;
        // commutative: one node for a + b and b + a
        int x = a.node(), y = b.node();
        if (y < x) std::swap(x, y);
        return made(Op::Add, x, y, 0.0, a.v + b.v);
    }
    friend Sym operator-(const Sym& a, const Sym& b)
    {
        if (a.isConstant() && b.isConstant()) return Sym(a.constant() - b.constant());
        if (b.isZero()) return a;
        if (a.isZero()) return -b;
        if (a.id >= 0 && a.id == b.id) return Sym(0.0);
        return made(Op::Sub, a.node(), b.node(), 0.0, a.v - b.v);
    }
    friend Sym operator*(const Sym& a, const Sym& b)
    {
        if (a.isConstant() && b.isConstant()) return Sym(a.constant() * b.constant());
        if (a.isZero() || b.isZero()) return Sym(0.0);
        if (a.isOne()) return b;
        if (b.isOne()) return a;
        if (a.isConstant() && a.constant() == -1.0) return -b;
        if (b.isConstant() && b.constant() == -1.0) return -a;
        int x = a.node(), y = b.node();
        if (y < x) std::swap(x, y);
        return made(Op::Mul, x, y, 0.0, a.v * b.v);
    }
    friend Sym operator/(const Sym& a, const Sym& b)
    {
        if (a.isConstant() && b.isConstant()) return Sym(a.constant() / b.constant());
        if (a.isZero()) return Sym(0.0);
        if (b.isOne()) return a;
        return made(Op::Div, a.node(), b.node(), 0.0, a.v / b.v);
    }
    friend Sym operator-(const Sym& a)
    {
        if (a.isConstant()) return Sym(-a.constant());
        const Node& n = graph().nodes[a.id];
        if (n.op == Op::Neg) return Sym(n.a, graph().nodes[n.a].v, true);
        return made(Op::Neg, a.node(), -1, 0.0, -a.v);
    }
    friend Sym operator+(const Sym& a) { return a; }

    friend bool operator<(const Sym& a, const Sym& b) { return compare(Cmp::Lt, a, b); }
    friend bool operator<=(const Sym& a, const Sym& b) { return compare(Cmp::Le, a, b); }
    friend bool operator>(const Sym& a, const Sym& b) { return compare(Cmp::Gt, a, b); }
    friend bool operator>=(const Sym& a, const Sym& b) { return compare(Cmp::Ge, a, b); }
    friend bool operator==(const Sym& a, const Sym& b) { return compare(Cmp::Eq, a, b); }
    friend bool operator!=(const Sym& a, const Sym& b) { return compare(Cmp::Ne, a, b); }

    static Sym made(Op op, int a, int b, double c, double v)
    { return Sym(graph().make(op, a, b, c, v), v, true); }

    static bool evaluate(Cmp cmp, double x, double y)
    {
        switch (cmp) {
        case Cmp::Lt: return x < y;
        case Cmp::Le: return x <= y;
        case Cmp::Gt: return x > y;
        case Cmp::Ge: return x >= y;
        case Cmp::Eq: return x == y;
        case Cmp::Ne: return x != y;
        }
        return false;
    }

    static bool compare(Cmp cmp, const Sym& a, const Sym& b)
    {
        if (a.isConstant() && b.isConstant()) {
            return evaluate(cmp, a.constant(), b.constant());
        }
        if (a.id >= 0 && a.id == b.id) {
            return cmp == Cmp::Le || cmp == Cmp::Ge || cmp == Cmp::Eq;
        }
        const bool outcome = evaluate(cmp, a.v, b.v);
        const int x = a.node(), y = b.node();
        for (const auto& c : graph().conditions) {
            if (c.cmp == cmp && c.a == x && c.b == y) {
                return outcome; // checked once
            }
        }
        graph().conditions.push_back({cmp, x, y, outcome});
        return outcome;
    }
};

inline Sym exp(const Sym& a)
{ return a.isConstant() ? Sym(std::exp(a.constant())) : Sym::made(Op::Exp, a.node(), -1, 0.0, std::exp(a.v)); }
inline Sym log(const Sym& a)
{ return a.isConstant() ? Sym(std::log(a.constant())) : Sym::made(Op::Log, a.node(), -1, 0.0, std::log(a.v)); }
inline Sym sqrt(const Sym& a)
{ return a.isConstant() ? Sym(std::sqrt(a.constant())) : Sym::made(Op::Sqrt, a.node(), -1, 0.0, std::sqrt(a.v)); }
inline Sym pow(const Sym& a, const Sym& b)
{
    if (a.isConstant() && b.isConstant()) return Sym(std::pow(a.constant(), b.constant()));
    if (b.isConstant()) return Sym::made(Op::PowC, a.node(), -1, b.constant(), std::pow(a.v, b.constant()));
    return Sym::made(Op::Pow, a.node(), b.node(), 0.0, std::pow(a.v, b.v));
}
inline Sym abs(const Sym& a) { return (a < Sym(0.0)) ? -a : a; }
inline Sym max(const Sym& a, const Sym& b) { return (a > b) ? a : b; }
inline Sym min(const Sym& a, const Sym& b) { return (a < b) ? a : b; }

//! A tracing scope: a fresh graph for the operations in it.
class Tracing
{
public:
    Tracing() : previous_(currentGraph()) { currentGraph() = &graph_; }
    ~Tracing() { currentGraph() = previous_; }
    Tracing(const Tracing&) = delete;
    Tracing& operator=(const Tracing&) = delete;
    Graph& graph() { return graph_; }

private:
    Graph graph_;
    Graph* previous_;
};

//! The derivatives of traced values in n slots, by forward mode with preaccumulation: every operation's partials in
//! its arguments are formed once; an operation whose result is read once is not differentiated slot by slot but its
//! partials are multiplied into its reader's (a linear combination of the nodes read more than once); only those
//! nodes get derivatives in every slot. This is the classical preaccumulation of automatic differentiation; for the
//! cubic's terms of ln phi, which depend on Z, A and B only, it gives three products per slot where differentiating
//! each operation in every slot takes ten or more.
//! seeds: the derivatives of the inputs (or of any node taken as an input) in the n slots.
//! Returns the derivatives of the targets in the n slots.
class Derivatives
{
public:
    Derivatives(Graph& g, int n) : g_(g), n_(n) {}

    void seed(const Sym& node, std::vector<Sym> slots)
    {
        if (node.isConstant()) throw std::logic_error("Opm::Trace: a constant cannot be seeded");
        slots_[node.id] = std::move(slots);
    }

    //! The derivatives of target in the n slots (zero for a constant).
    std::vector<Sym> of(const Sym& target)
    {
        if (target.isConstant()) return std::vector<Sym>(n_, Sym(0.0));
        prepare_({target.id});
        return slotsOf_(target.id);
    }

    //! The derivatives of several targets; the nodes they share are differentiated once.
    std::vector<std::vector<Sym>> of(const std::vector<Sym>& targets)
    {
        std::vector<int> ids;
        for (const auto& t : targets) {
            if (!t.isConstant()) ids.push_back(t.id);
        }
        prepare_(ids);
        std::vector<std::vector<Sym>> out;
        for (const auto& t : targets) {
            out.push_back(t.isConstant() ? std::vector<Sym>(n_, Sym(0.0)) : slotsOf_(t.id));
        }
        return out;
    }

private:
    // A coefficient is kept as a list of scaled terms and summed only where it is used (finalize_()), so that the
    // terms of a sum stay apart and like terms are collected: a coefficient whose terms are those of a sum the values
    // already hold, each read twice (the mixing rule's sum_j A_kj x_j), becomes that node times 2.
    struct Term
    {
        double scale;
        Sym node; // a constant node 1 for a constant term
    };
    using Terms = std::vector<Term>;
    using Combination = std::map<int, Terms>;

    Graph& g_;
    int n_;
    std::map<int, std::vector<Sym>> slots_;       // nodes with derivatives in every slot
    std::map<int, Combination> combination_;      // nodes read once: their derivative as a combination
    std::vector<int> uses_;
    std::vector<char> live_;

    Sym value_(int id) const { return Sym(id, g_.nodes[id].v, true); }

    void prepare_(const std::vector<int>& targets)
    {
        const int count = static_cast<int>(g_.nodes.size());
        uses_.assign(count, 0);
        live_.assign(count, 0);
        std::vector<int> stack(targets);
        for (int t : targets) uses_[t] += 2; // a target is materialized
        while (!stack.empty()) {
            const int id = stack.back();
            stack.pop_back();
            if (live_[id]) continue;
            live_[id] = 1;
            if (slots_.count(id)) continue; // seeded: its arguments do not matter
            for (int arg : {g_.nodes[id].a, g_.nodes[id].b}) {
                if (arg >= 0) {
                    ++uses_[arg];
                    stack.push_back(arg);
                }
            }
        }
        for (int id = 0; id < count; ++id) {
            if (live_[id] && !slots_.count(id) && !combination_.count(id)) {
                differentiate_(id);
            }
        }
    }

    // The derivative of an argument as a combination: itself if it has slots, its combination if it is read once.
    Combination argument_(int id) const
    {
        if (slots_.count(id)) return Combination{{id, Terms{{1.0, Sym(1.0)}}}};
        const auto it = combination_.find(id);
        return it == combination_.end() ? Combination{} : it->second;
    }

    static bool constantOnly_(const Terms& terms, double& total)
    {
        total = 0.0;
        for (const Term& t : terms) {
            if (!t.node.isConstant()) return false;
            total += t.scale * t.node.constant();
        }
        return true;
    }

    //! The sum of scaled terms in a canonical order: like terms collected; a scale common to all of them that is a
    //! power of two is taken out of the sum (exact); the others in the order of their nodes.
    static Sym finalize_(const Terms& terms)
    {
        double constant = 0.0;
        std::map<int, std::pair<Sym, double>> like;
        for (const Term& t : terms) {
            if (t.node.isConstant()) {
                constant += t.scale * t.node.constant();
            }
            else {
                auto [it, inserted] = like.try_emplace(t.node.id, t.node, 0.0);
                it->second.second += t.scale;
            }
        }
        Sym sum = Sym(0.0);
        if (!like.empty()) {
            const double m = like.begin()->second.second;
            int exponent = 0;
            bool common = m != 0.0 && std::frexp(std::abs(m), &exponent) == 0.5;
            for (const auto& [id, entry] : like) common = common && entry.second == m;
            for (const auto& [id, entry] : like) {
                if (entry.second == 0.0) continue;
                sum = sum + (common || entry.second == 1.0 ? entry.first
                                                           : entry.first * Sym(entry.second));
            }
            if (common) sum = sum * Sym(m);
        }
        return constant == 0.0 ? sum : sum + Sym(constant);
    }

    static void add_(Combination& into, const Combination& c, const Sym& factor)
    {
        if (factor.isZero()) return;
        for (const auto& [node, terms] : c) {
            Terms& target = into[node];
            if (factor.isConstant()) {
                for (const Term& t : terms) target.push_back({t.scale * factor.constant(), t.node});
                continue;
            }
            std::map<int, int> distinct;
            for (const Term& t : terms) distinct[t.node.isConstant() ? -1 : t.node.id] = 1;
            if (distinct.size() <= 2) {
                // the terms stay apart (a product's partials are few)
                for (const Term& t : terms) {
                    target.push_back({t.scale, t.node.isConstant() ? factor * t.node : t.node * factor});
                }
            }
            else {
                target.push_back({1.0, finalize_(terms) * factor});
            }
        }
    }

    // The derivatives in every slot of a combination of nodes with slots.
    std::vector<Sym> materialize_(const Combination& c) const
    {
        std::vector<Terms> perSlot(n_);
        for (const auto& [node, terms] : c) {
            const auto& ds = slots_.at(node);
            double total = 0.0;
            const bool constantCoefficient = constantOnly_(terms, total);
            const Sym coefficient = constantCoefficient ? Sym(total) : finalize_(terms);
            for (int k = 0; k < n_; ++k) {
                const Sym& v = ds[k];
                if (v.isZero()) continue;
                if (v.isConstant()) {
                    for (const Term& t : terms) perSlot[k].push_back({t.scale * v.constant(), t.node});
                }
                else if (constantCoefficient) {
                    perSlot[k].push_back({total, v});
                }
                else {
                    perSlot[k].push_back({1.0, coefficient * v});
                }
            }
        }
        std::vector<Sym> d(n_);
        for (int k = 0; k < n_; ++k) d[k] = finalize_(perSlot[k]);
        return d;
    }

    void differentiate_(int id)
    {
        const Node n = g_.nodes[id];
        Combination c;
        if (n.op == Op::Const || n.op == Op::Input) {
            combination_[id] = c; // an input without seed: no derivative
            return;
        }
        const Sym v = value_(id);
        const Sym a = n.a >= 0 ? value_(n.a) : Sym();
        const Sym b = n.b >= 0 ? value_(n.b) : Sym();
        switch (n.op) {
        case Op::Add: add_(c, argument_(n.a), Sym(1.0)); add_(c, argument_(n.b), Sym(1.0)); break;
        case Op::Sub: add_(c, argument_(n.a), Sym(1.0)); add_(c, argument_(n.b), Sym(-1.0)); break;
        case Op::Mul: add_(c, argument_(n.a), b); add_(c, argument_(n.b), a); break;
        case Op::Div: {
            const Sym inverse = Sym(1.0) / b;
            add_(c, argument_(n.a), inverse);
            add_(c, argument_(n.b), -(v * inverse));
            break;
        }
        case Op::Neg: add_(c, argument_(n.a), Sym(-1.0)); break;
        case Op::Exp: add_(c, argument_(n.a), v); break;
        case Op::Log:
            if (g_.nodes[n.a].op == Op::Exp) {
                // log(exp(u)): the derivative of u
                add_(c, argument_(g_.nodes[n.a].a), Sym(1.0));
            }
            else {
                add_(c, argument_(n.a), Sym(1.0) / a);
            }
            break;
        case Op::Sqrt: add_(c, argument_(n.a), Sym(0.5) / v); break;
        case Op::PowC: {
            // as DenseAd: the base must not be zero
            g_.conditions.push_back({Cmp::Ne, n.a, g_.constant(0.0), a.v != 0.0});
            add_(c, argument_(n.a), (v / a) * Sym(n.c));
            break;
        }
        case Op::Pow:
            add_(c, argument_(n.a), (v / a) * b);
            add_(c, argument_(n.b), log(a) * v);
            break;
        default: break;
        }
        if (uses_[id] > 1) {
            // read more than once: its derivative in every slot
            slots_[id] = materialize_(c);
        }
        else {
            combination_[id] = std::move(c);
        }
    }

    std::vector<Sym> slotsOf_(int id)
    {
        const auto it = slots_.find(id);
        if (it != slots_.end()) return it->second;
        // a target read once elsewhere, or a node not live
        return materialize_(argument_(id));
    }
};

//! The derivative of traced values along a scaling of some inputs, by Euler's theorem where it applies: with the
//! inputs of degree 1 (scaled by lambda) and every other input of degree 0, a node homogeneous of degree d (sums of
//! equal degrees, products, quotients, square roots and constant powers of homogeneous nodes) has the derivative
//! d * value along the scaling at lambda = 1, with no sum over the scaled inputs. Only the other nodes (a logarithm of
//! a sum of different degrees, ...) are differentiated, from their arguments.
class ScaleDerivatives
{
public:
    explicit ScaleDerivatives(Graph& g) : g_(g) {}

    //! Inputs (or nodes taken as inputs) of degree 1; every other input has degree 0.
    void scaled(const Sym& node) { if (!node.isConstant()) degree_[node.id] = 1.0; }

    //! The degree of a node; NaN where it is not homogeneous.
    double degree(int id)
    {
        const auto it = degree_.find(id);
        if (it != degree_.end()) return it->second;
        const Node& n = g_.nodes[id];
        const double nan = std::numeric_limits<double>::quiet_NaN();
        double d = 0.0;
        switch (n.op) {
        case Op::Const: case Op::Input: d = 0.0; break;
        case Op::Add: case Op::Sub: { const double x = degree(n.a), y = degree(n.b); d = (x == y) ? x : nan; break; }
        case Op::Mul: d = degree(n.a) + degree(n.b); break;
        case Op::Div: d = degree(n.a) - degree(n.b); break;
        case Op::Neg: d = degree(n.a); break;
        case Op::Sqrt: d = 0.5 * degree(n.a); break;
        case Op::PowC: d = n.c * degree(n.a); break;
        case Op::Exp: case Op::Log: d = degree(n.a) == 0.0 ? 0.0 : nan; break;
        case Op::Pow: d = (degree(n.a) == 0.0 && degree(n.b) == 0.0) ? 0.0 : nan; break;
        }
        return degree_[id] = d;
    }

    //! The derivative of a value along the scaling.
    Sym of(const Sym& value)
    {
        if (value.isConstant()) return Sym(0.0);
        return derivative_(value.id);
    }

private:
    Graph& g_;
    std::map<int, double> degree_;
    std::map<int, Sym> derivative_cache_;

    Sym value_(int id) const { return Sym(id, g_.nodes[id].v, true); }

    Sym derivative_(int id)
    {
        const auto it = derivative_cache_.find(id);
        if (it != derivative_cache_.end()) return it->second;
        const double d = degree(id);
        Sym result;
        if (d == d) {
            result = (d == 0.0) ? Sym(0.0) : value_(id) * Sym(d);
        }
        else {
            const Node n = g_.nodes[id];
            const Sym v = value_(id), a = value_(n.a);
            switch (n.op) {
            case Op::Add: result = derivative_(n.a) + derivative_(n.b); break;
            case Op::Sub: result = derivative_(n.a) - derivative_(n.b); break;
            case Op::Mul: result = derivative_(n.a) * value_(n.b) + a * derivative_(n.b); break;
            case Op::Div: result = (derivative_(n.a) - v * derivative_(n.b)) / value_(n.b); break;
            case Op::Neg: result = -derivative_(n.a); break;
            case Op::Exp: result = v * derivative_(n.a); break;
            case Op::Log:
                result = g_.nodes[n.a].op == Op::Exp ? derivative_(g_.nodes[n.a].a) : derivative_(n.a) / a;
                break;
            case Op::Sqrt: result = derivative_(n.a) * (Sym(0.5) / v); break;
            case Op::PowC: result = derivative_(n.a) * ((v / a) * Sym(n.c)); break;
            case Op::Pow:
                result = derivative_(n.a) * ((v / a) * value_(n.b)) + derivative_(n.b) * (log(a) * v);
                break;
            default: break;
            }
        }
        return derivative_cache_[id] = result;
    }
};

//! Rewrites the operations that only derivatives read, for speed, at round-off level: a divisor that several of
//! them divide by is inverted once and multiplied by, DenseAd's quotient rule (v d) / (v v) becomes d / v, and the
//! derivative of the log of an exp, (1 / e) * (e * d), becomes d. The
//! operations that values or conditions read are kept as traced, so the values are the C++'s to the last bit.
//! isValue[k] says whether outputs[k] is a value; the derivative outputs are redirected to the rewritten nodes.
inline void optimizeDerivatives(Graph& g,
                                std::vector<std::pair<std::string, Sym>>& outputs,
                                const std::vector<char>& isValue)
{
    const int count = static_cast<int>(g.nodes.size());
    auto mark = [&](std::vector<char>& flag, std::vector<int> stack) {
        while (!stack.empty()) {
            const int id = stack.back();
            stack.pop_back();
            if (id < 0 || flag[id]) continue;
            flag[id] = 1;
            stack.push_back(g.nodes[id].a);
            stack.push_back(g.nodes[id].b);
        }
    };
    std::vector<char> keep(count, 0), live(count, 0);
    std::vector<int> valueRoots, allRoots;
    for (std::size_t k = 0; k < outputs.size(); ++k) {
        if (outputs[k].second.isConstant()) continue;
        allRoots.push_back(outputs[k].second.id);
        if (isValue[k]) valueRoots.push_back(outputs[k].second.id);
    }
    for (const auto& c : g.conditions) {
        valueRoots.push_back(c.a);
        valueRoots.push_back(c.b);
        allRoots.push_back(c.a);
        allRoots.push_back(c.b);
    }
    mark(keep, valueRoots);
    mark(live, allRoots);
    auto isLeaf = [&](int id) { return g.nodes[id].op == Op::Const || g.nodes[id].op == Op::Input; };
    auto isSquareOf = [&](int product, int& v) {
        const Node& n = g.nodes[product];
        if (n.op != Op::Mul || n.a != n.b) return false;
        v = n.a;
        return true;
    };
    // the divisor of each derivative-only quotient, after (v d) / (v v) -> d / v
    std::vector<int> numerator(count, -1), divisor(count, -1), divisorUses(count, 0);
    for (int id = 0; id < count; ++id) {
        const Node& n = g.nodes[id];
        if (!live[id] || keep[id] || n.op != Op::Div) continue;
        numerator[id] = n.a;
        divisor[id] = n.b;
        int v;
        const Node& top = g.nodes[n.a];
        if (isSquareOf(n.b, v) && top.op == Op::Mul && (top.a == v || top.b == v)) {
            numerator[id] = top.a == v ? top.b : top.a;
            divisor[id] = v;
        }
        ++divisorUses[divisor[id]];
    }
    std::vector<int> rep(count, -1);
    auto R = [&](int id) {
        return (keep[id] || isLeaf(id)) ? Sym(id, g.nodes[id].v, true) : Sym(rep[id], g.nodes[rep[id]].v, true);
    };
    for (int id = 0; id < count; ++id) {
        if (!live[id] || keep[id] || isLeaf(id)) continue;
        const Node n = g.nodes[id]; // a copy: rebuilding appends nodes
        Sym result;
        switch (n.op) {
        case Op::Add: result = R(n.a) + R(n.b); break;
        case Op::Sub: result = R(n.a) - R(n.b); break;
        case Op::Mul: {
            // DenseAd's log of an exp: (1 / e) * (e * d) -> d
            int other = -1;
            for (const auto& [u, w] : {std::pair{n.a, n.b}, std::pair{n.b, n.a}}) {
                const Node& inverse = g.nodes[u];
                const Node& product = g.nodes[w];
                if (inverse.op == Op::Div && g.nodes[inverse.a].op == Op::Const && g.nodes[inverse.a].c == 1.0
                    && product.op == Op::Mul && (product.a == inverse.b || product.b == inverse.b)) {
                    other = product.a == inverse.b ? product.b : product.a;
                    break;
                }
            }
            result = other >= 0 ? R(other) : R(n.a) * R(n.b);
            break;
        }
        case Op::Neg: result = -R(n.a); break;
        case Op::Exp: result = exp(R(n.a)); break;
        case Op::Log: result = log(R(n.a)); break;
        case Op::Sqrt: result = sqrt(R(n.a)); break;
        case Op::PowC: result = pow(R(n.a), Sym(n.c)); break;
        case Op::Pow: result = pow(R(n.a), R(n.b)); break;
        case Op::Div: {
            const Sym top = R(numerator[id]);
            const Sym bottom = R(divisor[id]);
            result = divisorUses[divisor[id]] >= 2 ? top * (Sym(1.0) / bottom) : top / bottom;
            break;
        }
        default: break;
        }
        rep[id] = result.node();
    }
    for (std::size_t k = 0; k < outputs.size(); ++k) {
        auto& value = outputs[k].second;
        if (!isValue[k] && !value.isConstant()) {
            value = R(value.id);
        }
    }
}

//! Statistics of an emitted program.
struct EmitStats
{
    int statements = 0;
    int operations = 0;
    int conditions = 0;
};

//! The traced program for the outputs (target expression, value) as C++ statements on doubles: one named temporary
//! per node used more than once, the others written inline. Conditions are checked as soon as their operands are
//! known; "fail" is the statement for a condition that does not hold.
inline std::string emit(Graph& g,
                        const std::vector<std::pair<std::string, Sym>>& outputs,
                        const std::string& indent,
                        const std::string& fail,
                        EmitStats* stats = nullptr)
{
    const auto& nodes = g.nodes;
    const int count = static_cast<int>(nodes.size());
    std::vector<int> uses(count, 0);
    std::vector<char> live(count, 0);
    std::vector<int> roots;
    for (const auto& [target, value] : outputs) {
        if (!value.isConstant()) roots.push_back(value.id);
    }
    // a condition whose outcome is decided by constants only was never recorded
    for (const auto& c : g.conditions) {
        roots.push_back(c.a);
        roots.push_back(c.b);
    }
    std::vector<int> stack(roots);
    for (int r : roots) ++uses[r];
    while (!stack.empty()) {
        const int id = stack.back();
        stack.pop_back();
        if (live[id]) continue;
        live[id] = 1;
        const Node& n = nodes[id];
        for (int arg : {n.a, n.b}) {
            if (arg >= 0) {
                ++uses[arg];
                stack.push_back(arg);
            }
        }
    }

    std::vector<std::string> text(count);
    std::vector<char> named(count, 0);
    std::ostringstream out;
    out.precision(17);
    auto literal = [](double c) {
        std::ostringstream s;
        s.precision(17);
        s << c;
        std::string t = s.str();
        if (t.find_first_of(".eEni") == std::string::npos) t += ".0";
        return t.front() == '-' ? "(" + t + ")" : t;
    };
    auto ref = [&](int id) -> std::string {
        const Node& n = nodes[id];
        if (n.op == Op::Const) return literal(n.c);
        if (n.op == Op::Input) return n.name;
        return text[id];
    };
    int temporaries = 0, operations = 0;
    // the conditions, by the largest node they read
    std::multimap<int, const Condition*> pending;
    for (const auto& c : g.conditions) pending.emplace(std::max(c.a, c.b), &c);
    auto check = [&](int upTo) {
        while (!pending.empty() && pending.begin()->first <= upTo) {
            const Condition& c = *pending.begin()->second;
            static const char* symbol[] = {"<", "<=", ">", ">=", "==", "!="};
            const std::string test = ref(c.a) + " " + symbol[static_cast<int>(c.cmp)] + " " + ref(c.b);
            out << indent << "if (" << (c.outcome ? "!(" + test + ")" : test) << ") " << fail << "\n";
            pending.erase(pending.begin());
        }
    };
    check(-1);
    for (int id = 0; id < count; ++id) {
        const Node& n = nodes[id];
        if (n.op != Op::Const && n.op != Op::Input && live[id]) {
            const std::string a = n.a >= 0 ? ref(n.a) : "";
            const std::string b = n.b >= 0 ? ref(n.b) : "";
            std::string e;
            switch (n.op) {
            case Op::Add: e = "(" + a + " + " + b + ")"; break;
            case Op::Sub: e = "(" + a + " - " + b + ")"; break;
            case Op::Mul: e = "(" + a + "*" + b + ")"; break;
            case Op::Div: e = "(" + a + "/" + b + ")"; break;
            case Op::Neg: e = "(-" + a + ")"; break;
            case Op::Exp: e = "std::exp(" + a + ")"; break;
            case Op::Log: e = "std::log(" + a + ")"; break;
            case Op::Sqrt: e = "std::sqrt(" + a + ")"; break;
            case Op::PowC: e = "std::pow(" + a + ", " + literal(n.c) + ")"; break;
            case Op::Pow: e = "std::pow(" + a + ", " + b + ")"; break;
            default: break;
            }
            ++operations;
            if (uses[id] > 1) {
                const std::string t = "t" + std::to_string(temporaries++);
                out << indent << "const double " << t << " = " << e << ";\n";
                text[id] = t;
                named[id] = 1;
            }
            else {
                text[id] = e;
            }
        }
        check(id);
    }
    for (const auto& [target, value] : outputs) {
        out << indent << target << " = " << (value.isConstant() ? literal(value.constant()) : ref(value.id))
            << ";\n";
    }
    if (stats != nullptr) {
        stats->statements = temporaries;
        stats->operations = operations;
        stats->conditions = static_cast<int>(g.conditions.size());
    }
    return out.str();
}

} // namespace Opm::Trace

namespace Opm {

//! OPM's math toolbox for the traced double. scalarValue() gives the plain value at the sample (OPM uses it in checks
//! that throw, which are off the traced path); value() gives the traced value.
template <>
struct MathToolbox<Trace::Sym>
{
    using Sym = Trace::Sym;
    using Scalar = double;
    using ValueType = Sym;
    using InnerToolbox = MathToolbox<Sym>;

    static Sym value(const Sym& x) { return x; }
    static double scalarValue(const Sym& x) { return x.v; }
    static Sym createBlank(const Sym&) { return Sym(); }
    static Sym createConstant(double c) { return Sym(c); }
    static Sym createConstant(unsigned numDerivatives, double c)
    {
        if (numDerivatives != 0) throw std::logic_error("a traced double has no derivatives");
        return Sym(c);
    }
    static Sym createConstant(const Sym&, double c) { return Sym(c); }

    template <class LhsEval>
    static LhsEval decay(const Sym& x)
    {
        static_assert(std::is_same_v<LhsEval, Sym>,
                      "a traced value decays only to a traced value: a plain double would bake the sample in");
        return x;
    }

    static bool isSame(const Sym& a, const Sym& b, double tolerance)
    { return MathToolbox<double>::isSame(a.v, b.v, tolerance); }

    static Sym max(const Sym& a, const Sym& b) { return Trace::max(a, b); }
    static Sym min(const Sym& a, const Sym& b) { return Trace::min(a, b); }
    static Sym abs(const Sym& a) { return Trace::abs(a); }
    static Sym sqrt(const Sym& a) { return Trace::sqrt(a); }
    static Sym exp(const Sym& a) { return Trace::exp(a); }
    static Sym log(const Sym& a) { return Trace::log(a); }
    static Sym pow(const Sym& a, const Sym& b) { return Trace::pow(a, b); }
    static bool isfinite(const Sym& a) { return std::isfinite(a.v); }
    static bool isnan(const Sym& a) { return std::isnan(a.v); }
};

} // namespace Opm

#endif
