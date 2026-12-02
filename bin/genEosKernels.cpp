// genEosKernels.cpp: writes opm/material/eos/EosKernels.hpp, plain C++ on doubles for
//   - ln phi_i of a phase and its derivatives in the phase's mole fractions and pressure (CubicEOS), and
//   - the phase properties the flash model takes after the flash (the translated molar volume, the compressibility
//     factor, the density and the LBC viscosity) with the same derivatives,
// by running OPM's own C++ once on DenseAd::Evaluation<Sym, n> (OpmTrace.hpp): the mixing rule
// (CubicEOSParams::updateMix), the cubic's coefficients (CubicEOS::cubicCoefficients), the compressibility factor and
// ln phi (CubicEOS), the volume translation (CubicEOSParams::translationFactor, PTFlashParameterCache's volume
// shift), and the LBC correlation (ViscosityModels::LBCWithMolarDensity). Written here: only the order in which they
// are called (as GenericOilGasWaterFluidSystem::density()/viscosity() and the flash model compose them) and the root
// of the cubic: its value is an input (the flash solved it), its derivatives come from the implicit function theorem
// on the cubic as CubicEOS writes it (the molar volume is seeded in a slot of its own and the residual's slots give
// dV = -F_v / F_V). The pressure derivatives of the pure-component parameters are X / p: before tracing, the
// generator checks on CubicEOSParams::updatePure() with automatic differentiation that they are proportional to the
// pressure (checkPureProportionalToPressure()), and stops where they are not.
//
// Inputs of the generated functions: the phase's mole fractions x, the pure-component parameters A_ij (a, row-major)
// and B_i (b) and the volume shifts s, the mixture parameters A, B and the molar volume Vm of the phase's root as the
// parameter cache computes them on values, the pressure p and the temperature T; for the properties also the molar
// masses M [kg/mol], critical temperatures Tc [K], pressures pc [Pa] and volumes vc [m3/kmol], the low-pressure
// viscosities mys of the LBC correlation (they depend on T only; OPM computes and keeps them:
// ViscosityModels::lowPressureViscosity()) and the LBC coefficients. A function returns false where the C++ would
// take another path than the traced one (a mole fraction outside [0, 1], a non-positive viscosity, ...).
//
// Needs GCC (C++20) and OPM's headers, nothing else:
//   g++ -std=c++20 -O1 -I<opm-common> -I<opm-common build> genEosKernels.cpp -o genEosKernels
//   genEosKernels <output header> [components, default 2,3,4,5,6,7,8,9,10]
#include "config.h"

#include "OpmTrace.hpp"

#include <opm/material/densead/Evaluation.hpp>
#include <opm/material/densead/Math.hpp>
#include <opm/material/eos/CubicEOS.hpp>
#include <opm/material/eos/CubicEOSParams.hpp>
#include <opm/material/fluidsystems/PTFlashParameterCache.hpp>
#include <opm/material/viscositymodels/ViscosityModels.hpp>
#include <opm/input/eclipse/EclipseState/Compositional/CompositionalConfig.hpp>

#include <algorithm>
#include <array>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <optional>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

using Opm::Trace::Sym;
using EOSType = Opm::CompositionalConfig::EOSType;

// Rewrite the derivative-only operations (Opm::Trace::optimizeDerivatives()); off with DERIV8_PLAIN=1.
static const bool optimize = std::getenv("DERIV8_PLAIN") == nullptr;
// Derivatives by DenseAd on the symbolic number (DERIV8_DENSE=1) instead of the tracer's preaccumulating ones.
static const bool dense = std::getenv("DERIV8_DENSE") != nullptr;

//! The fluid system the equation of state is traced with: its component data are inputs of the generated code.
template <int N>
struct TraceFluidSystem
{
    using Scalar = Sym;
    static constexpr bool waterEnabled = false;
    static constexpr int numPhases = 2;
    static constexpr int numComponents = N;
    static constexpr int oilPhaseIdx = 0;
    static constexpr int gasPhaseIdx = 1;
    static constexpr int waterPhaseIdx = 2;

    static inline EOSType eos = EOSType::PR;
    static inline std::array<Sym, N> M, Tc, pc, vc, shift, mys;
    static inline std::array<Sym, 5> lbc;

    static unsigned numEosRegions() { return 1; }
    static EOSType eosType(unsigned) { return eos; }
    static Sym molarMass(unsigned i) { return M[i]; }
    static Sym criticalTemperature(unsigned i, unsigned) { return Tc[i]; }
    static Sym criticalPressure(unsigned i, unsigned) { return pc[i]; }
    static Sym criticalVolume(unsigned i, unsigned) { return vc[i]; }
    static Sym volumeShift(unsigned i, unsigned) { return shift[i]; }
    static const std::array<Sym, 5>& lbcCoefficients() { return lbc; }

    // The pure-component parameters are inputs of the generated code (the C++ computes them on values at run
    // time); CubicEOSParams::updatePure() is compiled with the cache but never called in a trace.
    [[noreturn]] static Sym notTraced() { throw std::logic_error("the pure parameters are not traced"); }
    static Sym acentricFactor(unsigned, unsigned) { notTraced(); }
    static Sym interactionCoefficient(unsigned, unsigned, unsigned) { notTraced(); }
    static std::optional<Sym> omegaA(unsigned, unsigned) { notTraced(); }
    static std::optional<Sym> omegaB(unsigned, unsigned) { notTraced(); }
};

template <int N, int numVars>
using Eval = Opm::DenseAd::Evaluation<Sym, numVars>;

// The Stiel-Thodos low-pressure viscosities depend on the temperature only; OPM keeps them per thread
// (ViscosityModels::componentLowPressureViscosity_()). The generated code takes them as inputs.
#define DERIV8_LBC_INPUT(N)                                                                             \
    namespace Opm {                                                                                     \
    template <>                                                                                         \
    template <>                                                                                         \
    DenseAd::Evaluation<Trace::Sym, N + 2>                                                              \
    ViscosityModels<Trace::Sym, TraceFluidSystem<N>>::componentLowPressureViscosity_<                   \
        DenseAd::Evaluation<Trace::Sym, N + 2>>(const DenseAd::Evaluation<Trace::Sym, N + 2>&,          \
                                                const unsigned compIdx, const Trace::Sym,               \
                                                const Trace::Sym, const Trace::Sym)                     \
    {                                                                                                   \
        return DenseAd::Evaluation<Trace::Sym, N + 2>(TraceFluidSystem<N>::mys[compIdx]);               \
    }                                                                                                   \
    }
// the same for the trace on values only
#define DERIV8_LBC_INPUT_VALUES(N)                                                                      \
    namespace Opm {                                                                                     \
    template <>                                                                                         \
    template <>                                                                                         \
    Trace::Sym ViscosityModels<Trace::Sym, TraceFluidSystem<N>>::componentLowPressureViscosity_<       \
        Trace::Sym>(const Trace::Sym&, const unsigned compIdx, const Trace::Sym, const Trace::Sym,      \
                    const Trace::Sym)                                                                   \
    {                                                                                                   \
        return TraceFluidSystem<N>::mys[compIdx];                                                       \
    }                                                                                                   \
    }
DERIV8_LBC_INPUT_VALUES(2)
DERIV8_LBC_INPUT_VALUES(3)
DERIV8_LBC_INPUT_VALUES(4)
DERIV8_LBC_INPUT_VALUES(5)
DERIV8_LBC_INPUT_VALUES(6)
DERIV8_LBC_INPUT_VALUES(7)
DERIV8_LBC_INPUT_VALUES(8)
DERIV8_LBC_INPUT_VALUES(9)
DERIV8_LBC_INPUT_VALUES(10)
DERIV8_LBC_INPUT(2)
DERIV8_LBC_INPUT(3)
DERIV8_LBC_INPUT(4)
DERIV8_LBC_INPUT(5)
DERIV8_LBC_INPUT(6)
DERIV8_LBC_INPUT(7)
DERIV8_LBC_INPUT(8)
DERIV8_LBC_INPUT(9)
DERIV8_LBC_INPUT(10)

//! One phase at its temperature, pressure and composition, as the parameter cache and the equation of state read it.
template <int N, class E>
struct TraceState
{
    using ValueType = E;
    E T, p;
    std::array<E, N> x;

    const E& temperature(unsigned) const { return T; }
    const E& pressure(unsigned) const { return p; }
    const E& moleFraction(unsigned, unsigned i) const { return x[i]; }
    E averageMolarMass(unsigned) const
    {
        // sum_c x_c M_c, as the fluid states compute it
        E mass = 0.0;
        for (unsigned c = 0; c < N; ++c) {
            mass += x[c] * TraceFluidSystem<N>::molarMass(c);
        }
        return mass;
    }
};

//! The pure-component parameters of a phase, set from the inputs; a cache takes them with takePure().
template <int N, class E>
struct TracePure : public Opm::CubicEOSParams<E, TraceFluidSystem<N>, 1, E>
{
    void set(EOSType eos, const E& T, const E& p, const std::array<std::array<E, N>, N>& a,
             const std::array<E, N>& b)
    {
        this->setEOSType(eos);
        this->setEosRegionIndex(0);
        for (unsigned i = 0; i < N; ++i) {
            this->Ai_[i] = 0.0; // not read by the mixing rule or ln phi
            this->Bi_[i] = b[i];
            this->translation_[i] = 1.0; // the fluid system applies it, not CubicEOS
            this->volumeShift_[i] = TraceFluidSystem<N>::volumeShift(i, 0);
            for (unsigned j = 0; j < N; ++j) {
                this->aCache_[i][j] = a[i][j];
            }
        }
        this->pureTemperature_ = T;
        this->purePressure_ = p;
        this->pureUpToDate_ = true;
    }
};

//! The parameter cache of the flash, with the phase's pure parameters taken from the inputs and its molar volume
//! set by the caller.
template <int N, class E>
struct TraceCache : public Opm::PTFlashParameterCache<E, TraceFluidSystem<N>, E>
{
    using Base = Opm::PTFlashParameterCache<E, TraceFluidSystem<N>, E>;
    TraceCache() : Base(0) {}

    void setPhase(const TraceState<N, E>& fs, unsigned phaseIdx, const TracePure<N, E>& pure)
    {
        const bool taken = phaseIdx == 0 ? this->oilPhaseParams_.takePure(pure, fs.T, fs.p)
                                         : this->gasPhaseParams_.takePure(pure, fs.T, fs.p);
        if (!taken) {
            throw std::logic_error("the traced cache did not take the pure-component parameters");
        }
        // the mixing rule only: the pure parameters are current (updateEosParams() would also compile
        // CubicEOSParams::updatePure(), which the trace never calls)
        this->updateMix_(fs, phaseIdx);
        this->volumeShift_[phaseIdx] = this->computeVolumeShift_(fs, phaseIdx);
    }

    //! The mixture parameters with the values of the cache on values (inputs), the derivatives of the mixing rule.
    void setMix(unsigned phaseIdx, const E& A, const E& B)
    {
        if (phaseIdx == 0) {
            this->oilPhaseParams_.setA(A);
            this->oilPhaseParams_.setB(B);
        }
        else {
            this->gasPhaseParams_.setA(A);
            this->gasPhaseParams_.setB(B);
        }
    }

    void setMolarVolume(unsigned phaseIdx, const E& Vm)
    {
        this->Vm_[phaseIdx] = Vm;
        this->VmUpToDate_[phaseIdx] = true;
    }
};

//! The traced inputs of one generated function and their sample values.
template <int N>
struct Inputs
{
    std::array<Sym, N> x, b;
    std::array<std::array<Sym, N>, N> a;
    Sym A, B, Vm, p, T;
};

// A sample state on the regular path: mole fractions inside (0, 1), a root above the covolume, positive properties.
// The sample decides nothing but the outcome of the comparisons the C++ makes (each is checked by the generated code).
struct SampleComponent { double M, Tc, pc, vc, omega, s, mys; };
static const SampleComponent sampleComponents[10] = {
    {0.016043, 190.6, 46.0e5, 0.0986, 0.008, -0.154, 0.0110},
    {0.044010, 304.2, 73.8e5, 0.0940, 0.225, -0.082, 0.0150},
    {0.030070, 305.4, 48.8e5, 0.1480, 0.098, -0.110, 0.0094},
    {0.044097, 369.8, 42.5e5, 0.2030, 0.152, -0.089, 0.0081},
    {0.058123, 425.2, 38.0e5, 0.2550, 0.193, -0.067, 0.0072},
    {0.086178, 507.4, 30.1e5, 0.3700, 0.296, -0.010, 0.0062},
    {0.142285, 617.7, 21.1e5, 0.6030, 0.490, 0.050, 0.0048},
    {0.200000, 700.0, 18.0e5, 0.8000, 0.600, 0.080, 0.0040},
    {0.282550, 755.0, 14.0e5, 1.0000, 0.750, 0.100, 0.0034},
    {0.400000, 820.0, 11.0e5, 1.3000, 0.900, 0.120, 0.0028},
};

template <int N>
Inputs<N> makeInputs(bool properties)
{
    using FS = TraceFluidSystem<N>;
    Inputs<N> in;
    const double T = 350.0, p = 100.0e5, R = Opm::Constants<double>::R;
    std::array<double, N> A, B;
    for (int i = 0; i < N; ++i) {
        const auto& c = sampleComponents[i];
        const double Tr = T / c.Tc, f = 0.37464 + c.omega * (1.54226 - 0.26992 * c.omega);
        const double alpha = (1 + f * (1 - std::sqrt(Tr))) * (1 + f * (1 - std::sqrt(Tr)));
        A[i] = 0.457235529 * alpha * (p / c.pc) / (Tr * Tr);
        B[i] = 0.077796074 * (p / c.pc) / Tr;
    }
    for (int i = 0; i < N; ++i) {
        in.x[i] = Sym::input("x[" + std::to_string(i) + "]", 1.0 / N);
        in.b[i] = Sym::input("b[" + std::to_string(i) + "]", B[i]);
        for (int j = i; j < N; ++j) {
            const std::string at = "[" + std::to_string(i * N + j) + "]";
            // A_ij = A_ji: one input
            in.a[i][j] = in.a[j][i] = Sym::input("a" + at, std::sqrt(A[i] * A[j]));
        }
    }
    double sampleA = 0.0, sampleB = 0.0;
    for (int i = 0; i < N; ++i) {
        sampleB += B[i] / N;
        for (int j = 0; j < N; ++j) {
            sampleA += std::sqrt(A[i] * A[j]) / (N * N);
        }
    }
    in.A = Sym::input("A", sampleA);
    in.B = Sym::input("B", sampleB);
    in.Vm = Sym::input("Vm", 0.7 * R * T / p);
    in.p = Sym::input("p", p);
    in.T = Sym::input("T", T);
    for (int i = 0; i < N; ++i) {
        FS::shift[i] = Sym::input("s[" + std::to_string(i) + "]", sampleComponents[i].s);
    }
    if (properties) {
        for (int i = 0; i < N; ++i) {
            const auto& c = sampleComponents[i];
            const std::string at = "[" + std::to_string(i) + "]";
            FS::M[i] = Sym::input("M" + at, c.M);
            FS::Tc[i] = Sym::input("Tc" + at, c.Tc);
            FS::pc[i] = Sym::input("pc" + at, c.pc);
            FS::vc[i] = Sym::input("vc" + at, c.vc);
            FS::mys[i] = Sym::input("mys" + at, c.mys);
        }
        const auto lbc = Opm::ViscosityModels<double, FS>::defaultLBCCoefficients();
        for (int k = 0; k < 5; ++k) {
            FS::lbc[k] = Sym::input("lbc[" + std::to_string(k) + "]", lbc[k]);
        }
    }
    else {
        for (int i = 0; i < N; ++i) {
            FS::M[i] = Sym(1.0); // not read by ln phi
        }
    }
    return in;
}

//! The phase of the inputs on evaluations: mole fractions in slots 0..N-1 (withComposition), the pressure in the next
//! slot (withPressure), the molar volume of the root in the last slot; the cache holds the phase with the molar volume
//! of the root and its derivatives by the implicit function theorem.
template <int N, int numVars, bool withComposition, bool withPressure>
struct TracedPhase
{
    using E = Eval<N, numVars>;
    static constexpr int pressureSlot = withComposition ? N : 0;
    static constexpr int rootSlot = numVars - 1;

    TraceState<N, E> fs;
    TraceCache<N, E> cache;
    std::array<E, N> b; // B_i with their pressure derivatives

    TracedPhase(EOSType eos, const Inputs<N>& in)
    {
        fs.T = E(in.T);
        fs.p = E(in.p);
        if constexpr (withPressure) {
            fs.p.setDerivative(pressureSlot, 1.0);
        }
        for (int i = 0; i < N; ++i) {
            fs.x[i] = E(in.x[i]);
            if constexpr (withComposition) {
                fs.x[i].setDerivative(i, 1.0);
            }
        }
        // The pure-component parameters, with their pressure derivatives where asked for: CubicEOSParams
        // computes them proportional to the pressure at a constant temperature (checkPureProportionalToPressure()
        // proves it on that code before anything is traced), so d X / dp = X / p.
        std::array<std::array<E, N>, N> a;
        b = std::array<E, N>{};
        const Sym perPressure = Sym(1.0) / in.p;
        for (int i = 0; i < N; ++i) {
            b[i] = E(in.b[i]);
            if constexpr (withPressure) {
                b[i].setDerivative(pressureSlot, in.b[i] * perPressure);
            }
            for (int j = 0; j < N; ++j) {
                a[i][j] = E(in.a[i][j]);
                if constexpr (withPressure) {
                    a[i][j].setDerivative(pressureSlot, in.a[i][j] * perPressure);
                }
            }
        }
        TracePure<N, E> pure;
        pure.set(eos, fs.T, fs.p, a, b);
        cache.setPhase(fs, 0, pure);
        // The values of A and B are those the parameter cache on values computed with the same operations: inputs.
        // The mixing rule gives their derivatives.
        E A = cache.A(0);
        E B = cache.B(0);
        A.setValue(in.A);
        B.setValue(in.B);
        cache.setMix(0, A, B);

        // The root: the molar volume in its own slot, the cubic of CubicEOS at its compressibility factor, and the
        // implicit function theorem dVm = -dF / F_Vm in every other slot.
        using CubicEOS = Opm::CubicEOS<E, TraceFluidSystem<N>>;
        E seeded(in.Vm);
        seeded.setDerivative(rootSlot, 1.0);
        cache.setMolarVolume(0, seeded);
        const E Z = CubicEOS::template compressibilityFactor<E>(fs, cache, 0);
        const auto c = CubicEOS::cubicCoefficients(E(cache.A(0)), E(cache.B(0)), E(cache.m1(0)), E(cache.m2(0)));
        const E F = ((c[0] * Z + c[1]) * Z + c[2]) * Z + c[3];
        E Vm(in.Vm);
        for (int k = 0; k < rootSlot; ++k) {
            Vm.setDerivative(k, -F.derivative(k) / F.derivative(rootSlot));
        }
        cache.setMolarVolume(0, Vm);
    }
};

static std::string signatureLnPhi(int n, int eos, bool dx, bool dp)
{
    return "template <>\ninline bool lnPhi<" + std::to_string(n) + ", " + std::to_string(eos) + ", "
        + (dx ? "true" : "false") + ", " + (dp ? "true" : "false") + ">(\n"
        "    [[maybe_unused]] const double* x, [[maybe_unused]] const double* a,\n"
        "    [[maybe_unused]] const double* b, [[maybe_unused]] const double* s,\n"
        "    [[maybe_unused]] const double A, [[maybe_unused]] const double B,\n"
        "    [[maybe_unused]] const double Vm,\n"
        "    [[maybe_unused]] const double p, [[maybe_unused]] const double T,\n"
        "    [[maybe_unused]] double* lnPhi, [[maybe_unused]] double* dx, [[maybe_unused]] double* dp)\n";
}

static std::string propertiesSignature(int n, int eosIndex)
{
    return "\ntemplate <>\ninline bool phaseProperties<" + std::to_string(n) + ", " + std::to_string(eosIndex)
        + ">(\n"
          "    [[maybe_unused]] const double* x, [[maybe_unused]] const double* a,\n"
          "    [[maybe_unused]] const double* b, [[maybe_unused]] const double* s,\n"
          "    [[maybe_unused]] const double* M, [[maybe_unused]] const double* Tc,\n"
          "    [[maybe_unused]] const double* pc, [[maybe_unused]] const double* vc,\n"
          "    [[maybe_unused]] const double* mys, [[maybe_unused]] const double* lbc,\n"
          "    [[maybe_unused]] const double A, [[maybe_unused]] const double B,\n"
          "    [[maybe_unused]] const double Vm, [[maybe_unused]] const double p,\n"
          "    [[maybe_unused]] const double T, [[maybe_unused]] double* value,\n"
          "    [[maybe_unused]] double* slope)\n{\n";
}

//! The phase of the inputs traced on values only, with the tracer's derivatives (Opm::Trace::Derivatives): mole
//! fractions in slots 0..N-1 (withComposition), the pressure in the next slot (withPressure), the molar volume of the
//! root in the last slot; total() adds the root's derivatives by the implicit function theorem.
template <int N, bool withComposition, bool withPressure>
struct ValuePhase
{
    static constexpr int pressureSlot = withComposition ? N : 0;
    static constexpr int numSlots = (withComposition ? N : 0) + (withPressure ? 1 : 0) + 1;
    static constexpr int rootSlot = numSlots - 1;

    TraceState<N, Sym> fs;
    TraceCache<N, Sym> cache;
    Opm::Trace::Derivatives derivatives;
    std::vector<Sym> rootSlots; // d Vm in every slot but the root's

    ValuePhase(EOSType eos, const Inputs<N>& in)
        : derivatives(Opm::Trace::graph(), numSlots)
    {
        fs.T = in.T;
        fs.p = in.p;
        for (int i = 0; i < N; ++i) {
            fs.x[i] = in.x[i];
        }
        std::array<std::array<Sym, N>, N> a = in.a;
        std::array<Sym, N> b = in.b;
        TracePure<N, Sym> pure;
        pure.set(eos, fs.T, fs.p, a, b);
        cache.setPhase(fs, 0, pure);
        const Sym mixA = cache.A(0);
        const Sym mixB = cache.B(0);
        // the values of A and B are the cache's on values (inputs), their derivatives the mixing rule's
        cache.setMix(0, in.A, in.B);

        // seeds: x_j, p, the pure parameters proportional to p (checkPureProportionalToPressure()), the root
        const auto unit = [](int k) { std::vector<Sym> d(numSlots, Sym(0.0)); d[k] = Sym(1.0); return d; };
        const Sym perPressure = Sym(1.0) / in.p;
        const auto alongPressure = [&](const Sym& X) {
            std::vector<Sym> d(numSlots, Sym(0.0));
            if constexpr (withPressure) {
                d[pressureSlot] = X * perPressure;
            }
            return d;
        };
        for (int i = 0; i < N; ++i) {
            derivatives.seed(in.x[i], withComposition ? unit(i) : std::vector<Sym>(numSlots, Sym(0.0)));
            derivatives.seed(in.b[i], alongPressure(in.b[i]));
            for (int j = i; j < N; ++j) {
                derivatives.seed(in.a[i][j], alongPressure(in.a[i][j]));
            }
        }
        derivatives.seed(in.p, withPressure ? unit(pressureSlot) : std::vector<Sym>(numSlots, Sym(0.0)));
        derivatives.seed(in.Vm, unit(rootSlot));
        derivatives.seed(in.A, derivatives.of(mixA));
        derivatives.seed(in.B, derivatives.of(mixB));

        // the root: the cubic of CubicEOS at the compressibility factor of the molar volume, F(Vm) = 0
        cache.setMolarVolume(0, in.Vm);
        using CubicEOS = Opm::CubicEOS<Sym, TraceFluidSystem<N>>;
        const Sym Z = CubicEOS::template compressibilityFactor<Sym>(fs, cache, 0);
        const auto c = CubicEOS::cubicCoefficients(cache.A(0), cache.B(0), cache.m1(0), cache.m2(0));
        const Sym F = ((c[0] * Z + c[1]) * Z + c[2]) * Z + c[3];
        const auto dF = derivatives.of(F);
        const Sym perF = Sym(-1.0) / dF[rootSlot];
        rootSlots.assign(rootSlot, Sym(0.0));
        for (int k = 0; k < rootSlot; ++k) {
            rootSlots[k] = dF[k] * perF;
        }
    }

    //! The derivatives of the values in every slot but the root's, the root's derivatives included.
    std::vector<std::vector<Sym>> total(const std::vector<Sym>& values)
    {
        auto d = derivatives.of(values);
        for (auto& slots : d) {
            const Sym byRoot = slots[rootSlot];
            slots.resize(rootSlot);
            for (int k = 0; k < rootSlot; ++k) {
                slots[k] = slots[k] + byRoot * rootSlots[k];
            }
        }
        return d;
    }
};

template <int N, bool dx, bool dp>
std::string traceLnPhiValues(EOSType eos, int eosIndex, std::ostream& report)
{
    Opm::Trace::Tracing tracing;
    const Inputs<N> in = makeInputs<N>(false);
    TraceFluidSystem<N>::eos = eos;
    ValuePhase<N, dx, dp> phase(eos, in);
    std::array<Sym, N> lnPhi;
    Opm::CubicEOS<Sym, TraceFluidSystem<N>>::computeLogFugacityCoefficients(phase.fs, phase.cache, 0, lnPhi);
    // the fluid system multiplies the coefficient by the volume translation factor of CubicEOSParams
    using Params = Opm::CubicEOSParams<Sym, TraceFluidSystem<N>, 0, Sym>;
    std::vector<Sym> translated(N);
    for (int i = 0; i < N; ++i) {
        translated[i] = lnPhi[i] + log(Params::translationFactor(TraceFluidSystem<N>::shift[i], in.b[i]));
    }
    std::vector<std::pair<std::string, Sym>> outputs;
    for (int i = 0; i < N; ++i) {
        outputs.emplace_back("lnPhi[" + std::to_string(i) + "]", lnPhi[i]);
    }
    if constexpr (dx || dp) {
        const auto d = phase.total(translated);
        if constexpr (dx) {
            for (int i = 0; i < N; ++i) {
                for (int j = 0; j < N; ++j) {
                    outputs.emplace_back("dx[" + std::to_string(i * N + j) + "]", d[i][j]);
                }
            }
        }
        if constexpr (dp) {
            for (int i = 0; i < N; ++i) {
                outputs.emplace_back("dp[" + std::to_string(i) + "]", d[i][ValuePhase<N, dx, dp>::pressureSlot]);
            }
        }
    }
    std::vector<char> isValue(outputs.size(), 0);
    std::fill(isValue.begin(), isValue.begin() + N, 1);
    if (optimize) {
        Opm::Trace::optimizeDerivatives(tracing.graph(), outputs, isValue);
    }
    Opm::Trace::EmitStats stats;
    const std::string body = Opm::Trace::emit(tracing.graph(), outputs, "    ", "return false;", &stats);
    report << "lnPhi N=" << N << " eos=" << eosIndex << " dx=" << dx << " dp=" << dp << ": " << stats.operations
           << " operations, " << stats.statements << " temporaries, " << stats.conditions << " conditions\n";
    return "\n" + signatureLnPhi(N, eosIndex, dx, dp) + "{\n" + body + "    return true;\n}\n";
}

template <int N>
std::string tracePropertiesValues(EOSType eos, int eosIndex, std::ostream& report)
{
    using FS = TraceFluidSystem<N>;
    Opm::Trace::Tracing tracing;
    const Inputs<N> in = makeInputs<N>(true);
    TraceFluidSystem<N>::eos = eos;
    ValuePhase<N, true, true> phase(eos, in);
    const auto& fs = phase.fs;
    auto& cache = phase.cache;
    // GenericOilGasWaterFluidSystem::density() and viscosity(), and the flash model's compressibility factor
    const Sym Vc = cache.correctedMolarVolume(0);
    const Sym Z = Opm::CubicEOS<Sym, FS>::template compressibilityFactor<Sym>(fs, cache, 0);
    const Sym rho = fs.averageMolarMass(0) / Vc;
    const Sym molarDensity = rho / fs.averageMolarMass(0);
    const Sym mu = Opm::ViscosityModels<Sym, FS>::LBCWithMolarDensity(fs, molarDensity, 0u, 0u);
    const std::vector<Sym> properties = {Vc, Z, rho, mu};
    const auto d = phase.total(properties);
    std::vector<std::pair<std::string, Sym>> outputs;
    for (int q = 0; q < 4; ++q) {
        outputs.emplace_back("value[" + std::to_string(q) + "]", properties[q]);
    }
    for (int q = 0; q < 4; ++q) {
        for (int j = 0; j <= N; ++j) {
            outputs.emplace_back("slope[" + std::to_string(q * (N + 1) + j) + "]", d[q][j]);
        }
    }
    std::vector<char> isValue(outputs.size(), 0);
    std::fill(isValue.begin(), isValue.begin() + 4, 1);
    if (optimize) {
        Opm::Trace::optimizeDerivatives(tracing.graph(), outputs, isValue);
    }
    Opm::Trace::EmitStats stats;
    const std::string body = Opm::Trace::emit(tracing.graph(), outputs, "    ", "return false;", &stats);
    report << "phaseProperties N=" << N << " eos=" << eosIndex << ": " << stats.operations << " operations, "
           << stats.statements << " temporaries, " << stats.conditions << " conditions\n";
    return propertiesSignature(N, eosIndex) + body + "    return true;\n}\n";
}


template <int N, bool dx, bool dp>
std::string traceLnPhi(EOSType eos, int eosIndex, std::ostream& report)
{
    constexpr int numVars = (dx ? N : 0) + (dp ? 1 : 0) + 1;
    Opm::Trace::Tracing tracing;
    const Inputs<N> in = makeInputs<N>(false);
    // before the cache is made: it takes the equation of state from the fluid system
    TraceFluidSystem<N>::eos = eos;
    TracedPhase<N, numVars, dx, dp> phase(eos, in);
    using E = typename TracedPhase<N, numVars, dx, dp>::E;
    std::array<E, N> lnPhi;
    Opm::CubicEOS<E, TraceFluidSystem<N>>::computeLogFugacityCoefficients(phase.fs, phase.cache, 0, lnPhi);

    std::vector<std::pair<std::string, Sym>> outputs;
    for (int i = 0; i < N; ++i) {
        outputs.emplace_back("lnPhi[" + std::to_string(i) + "]", lnPhi[i].value());
    }
    if constexpr (dx) {
        for (int i = 0; i < N; ++i) {
            for (int j = 0; j < N; ++j) {
                outputs.emplace_back("dx[" + std::to_string(i * N + j) + "]", lnPhi[i].derivative(j));
            }
        }
    }
    if constexpr (dp) {
        // the fluid system multiplies the coefficient by the volume translation factor of CubicEOSParams
        using Params = Opm::CubicEOSParams<E, TraceFluidSystem<N>, 0, E>;
        for (int i = 0; i < N; ++i) {
            const E lnTranslation = log(Params::translationFactor(TraceFluidSystem<N>::shift[i], phase.b[i]));
            outputs.emplace_back("dp[" + std::to_string(i) + "]",
                                 (lnPhi[i] + lnTranslation).derivative(TracedPhase<N, numVars, dx, dp>::pressureSlot));
        }
    }
    std::vector<char> isValue(outputs.size(), 0);
    std::fill(isValue.begin(), isValue.begin() + N, 1);
    if (optimize) {
        Opm::Trace::optimizeDerivatives(tracing.graph(), outputs, isValue);
    }
    Opm::Trace::EmitStats stats;
    const std::string body = Opm::Trace::emit(tracing.graph(), outputs, "    ", "return false;", &stats);
    report << "lnPhi N=" << N << " eos=" << eosIndex << " dx=" << dx << " dp=" << dp << ": " << stats.operations
        << " operations, " << stats.statements << " temporaries, " << stats.conditions << " conditions\n";
    return "\n" + signatureLnPhi(N, eosIndex, dx, dp) + "{\n" + body + "    return true;\n}\n";
}

template <int N>
std::string traceProperties(EOSType eos, int eosIndex, std::ostream& report)
{
    constexpr int numVars = N + 2;
    using FS = TraceFluidSystem<N>;
    Opm::Trace::Tracing tracing;
    const Inputs<N> in = makeInputs<N>(true);
    TraceFluidSystem<N>::eos = eos;
    TracedPhase<N, numVars, true, true> phase(eos, in);
    using E = typename TracedPhase<N, numVars, true, true>::E;
    const auto& fs = phase.fs;
    auto& cache = phase.cache;

    // GenericOilGasWaterFluidSystem::density() and viscosity(), and the flash model's compressibility factor
    const E Vc = cache.correctedMolarVolume(0);
    const E Z = Opm::CubicEOS<E, FS>::template compressibilityFactor<E>(fs, cache, 0);
    const E rho = fs.averageMolarMass(0) / Vc;
    const E molarDensity = rho / fs.averageMolarMass(0);
    const E mu = Opm::ViscosityModels<Sym, FS>::LBCWithMolarDensity(fs, molarDensity, 0u, 0u);

    std::vector<std::pair<std::string, Sym>> outputs;
    const std::array<const E*, 4> properties = {&Vc, &Z, &rho, &mu};
    for (int q = 0; q < 4; ++q) {
        outputs.emplace_back("value[" + std::to_string(q) + "]", properties[q]->value());
    }
    for (int q = 0; q < 4; ++q) {
        for (int j = 0; j <= N; ++j) {
            outputs.emplace_back("slope[" + std::to_string(q * (N + 1) + j) + "]", properties[q]->derivative(j));
        }
    }
    std::vector<char> isValue(outputs.size(), 0);
    std::fill(isValue.begin(), isValue.begin() + 4, 1);
    if (optimize) {
        Opm::Trace::optimizeDerivatives(tracing.graph(), outputs, isValue);
    }
    Opm::Trace::EmitStats stats;
    const std::string body = Opm::Trace::emit(tracing.graph(), outputs, "    ", "return false;", &stats);
    report << "phaseProperties N=" << N << " eos=" << eosIndex << ": " << stats.operations << " operations, "
        << stats.statements << " temporaries, " << stats.conditions << " conditions\n";
    return propertiesSignature(N, eosIndex) + body + "    return true;\n}\n";
}


//! A fluid system of random components, for checking a property of CubicEOSParams on plain numbers.
template <int N>
struct CheckFluidSystem
{
    using Scalar = double;
    static constexpr int numComponents = N;
    static inline std::array<double, N> Tc, pc, omega, shift, overrideA, overrideB;
    static inline std::array<double, N * N> k;
    static inline bool overrides = false;
    static double criticalTemperature(unsigned i, unsigned) { return Tc[i]; }
    static double criticalPressure(unsigned i, unsigned) { return pc[i]; }
    static double acentricFactor(unsigned i, unsigned) { return omega[i]; }
    static double volumeShift(unsigned i, unsigned) { return shift[i]; }
    static double interactionCoefficient(unsigned i, unsigned j, unsigned) { return k[i * N + j]; }
    static std::optional<double> omegaA(unsigned i, unsigned)
    { return overrides ? std::optional<double>(overrideA[i]) : std::nullopt; }
    static std::optional<double> omegaB(unsigned i, unsigned)
    { return overrides ? std::optional<double>(overrideB[i]) : std::nullopt; }
};

/*!
 * The traced code takes the pressure derivatives of the pure-component parameters A_i, B_i and A_ij as X / p: this
 * checks on CubicEOSParams::updatePure() itself, with automatic differentiation in the pressure, that they are
 * proportional to the pressure at a constant temperature, at random fluids and states, for every equation of state,
 * with and without the OMEGAA / OMEGAB overrides. The generator stops where they are not: then the generated code
 * has to take the derivatives as inputs.
 */
template <int N>
bool checkPureProportionalToPressure(std::ostream& report)
{
    using FS = CheckFluidSystem<N>;
    using E1 = Opm::DenseAd::Evaluation<double, 1>;
    std::mt19937 random(20261202);
    std::uniform_real_distribution<double> unit(0.0, 1.0);
    double largest = 0.0;
    for (const auto eos : {EOSType::PR, EOSType::PRCORR, EOSType::RK, EOSType::SRK}) {
        for (const bool overrides : {false, true}) {
            for (int sample = 0; sample < 200; ++sample) {
                FS::overrides = overrides;
                for (int i = 0; i < N; ++i) {
                    FS::Tc[i] = 150.0 + 700.0 * unit(random);
                    FS::pc[i] = 1.0e6 + 7.0e6 * unit(random);
                    FS::omega[i] = 1.0 * unit(random); // both sides of PRCORR's 0.49
                    FS::shift[i] = 0.3 * (unit(random) - 0.5);
                    FS::overrideA[i] = 0.4 + 0.1 * unit(random);
                    FS::overrideB[i] = 0.07 + 0.02 * unit(random);
                    for (int j = 0; j < N; ++j) {
                        FS::k[i * N + j] = FS::k[j * N + i] = (i == j) ? 0.0 : 0.1 * unit(random);
                    }
                }
                Opm::CubicEOSParams<E1, FS, 0, E1> params;
                params.setEOSType(eos);
                params.setEosRegionIndex(0);
                E1 p(std::exp(std::log(1e4) + unit(random) * std::log(1e5)));
                p.setDerivative(0, 1.0);
                params.updatePure(E1(200.0 + 400.0 * unit(random)), p);
                const auto off = [&](const E1& X) {
                    const double d = std::abs(p.value() * X.derivative(0) - X.value()) / std::abs(X.value());
                    largest = std::max(largest, d);
                    return !(d <= 1e-12);
                };
                for (unsigned i = 0; i < N; ++i) {
                    if (off(params.Ai(i)) || off(params.Bi(i))) return false;
                    for (unsigned j = 0; j < N; ++j) {
                        if (off(params.aCache(i, j))) return false;
                    }
                }
            }
        }
    }
    report << "pure parameters proportional to the pressure (" << N << " components): largest |p dX/dp - X| / |X| "
        << largest << "\n";
    return true;
}

// The equations of state, as the index the generated functions take: m1 and m2 are constants of the code.
static const std::array<std::pair<EOSType, const char*>, 3> eosTypes
    = {{{EOSType::PR, "PR (and PRCORR)"}, {EOSType::RK, "RK"}, {EOSType::SRK, "SRK"}}};

template <int N>
void generate(std::ostream& out, std::ostream& report)
{
    if (!checkPureProportionalToPressure<N>(report)) {
        throw std::runtime_error("CubicEOSParams: the pure-component parameters are not proportional to the "
                                 "pressure; the generated code has to take their pressure derivatives as inputs");
    }
    out << "\ntemplate <>\ninline constexpr bool available<" << N << "> = true;\n";
    for (int e = 0; e < static_cast<int>(eosTypes.size()); ++e) {
        const EOSType eos = eosTypes[e].first;
        if (dense) {
            out << traceLnPhi<N, false, false>(eos, e, report);
            out << traceLnPhi<N, true, false>(eos, e, report);
            out << traceLnPhi<N, false, true>(eos, e, report);
            out << traceLnPhi<N, true, true>(eos, e, report);
            out << traceProperties<N>(eos, e, report);
        }
        else {
            out << traceLnPhiValues<N, false, false>(eos, e, report);
            out << traceLnPhiValues<N, true, false>(eos, e, report);
            out << traceLnPhiValues<N, false, true>(eos, e, report);
            out << traceLnPhiValues<N, true, true>(eos, e, report);
            out << tracePropertiesValues<N>(eos, e, report);
        }
    }
}

static const char* header = R"(// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
/*
  This file is part of the Open Porous Media project (OPM).

  OPM is free software: you can redistribute it and/or modify
  it under the terms of the GNU General Public License as published by
  the Free Software Foundation, either version 2 of the License, or
  (at your option) any later version.

  OPM is distributed in the hope that it will be useful,
  but WITHOUT ANY WARRANTY; without even the implied warranty of
  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
  GNU General Public License for more details.

  You should have received a copy of the GNU General Public License
  along with OPM.  If not, see <http://www.gnu.org/licenses/>.

  Consult the COPYING file in the top-level source directory of this
  module for the precise wording of the license and the list of
  copyright holders.
*/
/*!
 * \file
 *
 * \brief ln phi of a phase of the cubic equation of state and the properties
 *        the flash model takes after the flash, with their derivatives in
 *        the phase's mole fractions and pressure, on plain numbers.
 *
 * The code is OPM's own C++ (CubicEOSParams::updateMix(),
 * CubicEOS::cubicCoefficients(), CubicEOS::computeLogFugacityCoefficients(),
 * PTFlashParameterCache's volume translation, the density and viscosity of
 * GenericOilGasWaterFluidSystem with ViscosityModels::LBCWithMolarDensity())
 * run once on DenseAd::Evaluation of a symbolic number, with the root of
 * the cubic by the implicit function theorem: every derivative is DenseAd's,
 * the operations on derivatives that are zero are removed and identical
 * operations are shared. A function returns false where the C++ takes
 * another path than the traced one.
 *
 * lnPhi<N, eos, withComposition, withPressure>() and phaseProperties<N, eos>():
 * eos 0 is PR (and PRCORR), 1 RK, 2 SRK. Inputs: the mole fractions x of the
 * phase, A_ij (a, row-major) and B_i (b) of its pure components, their volume
 * shifts s, the mixture parameters A and B and the molar volume Vm of its
 * root as the parameter cache computes them on values, the pressure p and the
 * temperature T; for the properties also the molar masses M [kg/mol], critical
 * temperatures Tc [K], pressures pc [Pa] and volumes vc [m3/kmol], the
 * low-pressure viscosities mys of the LBC correlation and its coefficients
 * lbc. lnPhi receives ln phi_i without the volume translation, dx[i * N + j]
 * d ln phi_i / d x_j, dp[i] d ln phi_i / d p of the translated coefficient.
 * The pure-component parameters are proportional to the pressure at a
 * constant temperature, as genEosKernels checks on CubicEOSParams before it
 * traces anything. value receives the translated
 * molar volume, the compressibility factor, the density and the viscosity,
 * slope[q * (N + 1) + j] their derivatives in x_j and slope[q * (N + 1) + N]
 * in p.
 *
 * \attention THIS FILE GETS AUTOMATICALLY GENERATED BY genEosKernels FROM
 *            OPM'S OWN C++. DO NOT EDIT IT MANUALLY!
 */
#ifndef OPM_EOS_KERNELS_HPP
#define OPM_EOS_KERNELS_HPP

#include <cmath>

namespace Opm::EosKernels {

template <int numComponents>
inline constexpr bool available = false;

template <int numComponents, int eos, bool withComposition, bool withPressure>
bool lnPhi(const double* x, const double* a, const double* b, const double* s, double A, double B,
           double Vm, double p, double T, double* lnPhi, double* dx, double* dp);

template <int numComponents, int eos>
bool phaseProperties(const double* x, const double* a, const double* b, const double* s,
                     const double* M, const double* Tc,
                     const double* pc, const double* vc, const double* mys, const double* lbc,
                     double A, double B, double Vm, double p, double T, double* value, double* slope);
)";

int main(int argc, char** argv)
{
    if (argc < 2) {
        std::cerr << "usage: " << argv[0] << " <output header> [components, e.g. 2,3,4,6]\n";
        return 2;
    }
    std::vector<int> components = {2, 3, 4, 5, 6, 7, 8, 9, 10};
    if (argc > 2) {
        components.clear();
        std::string list = argv[2];
        for (std::size_t pos = 0; pos < list.size();) {
            const std::size_t end = list.find(',', pos);
            components.push_back(std::stoi(list.substr(pos, end - pos)));
            pos = end == std::string::npos ? list.size() : end + 1;
        }
    }
    std::ofstream out(argv[1]);
    out << header;
    for (int n : components) {
        switch (n) {
        case 2: generate<2>(out, std::cerr); break;
        case 3: generate<3>(out, std::cerr); break;
        case 4: generate<4>(out, std::cerr); break;
        case 5: generate<5>(out, std::cerr); break;
        case 6: generate<6>(out, std::cerr); break;
        case 7: generate<7>(out, std::cerr); break;
        case 8: generate<8>(out, std::cerr); break;
        case 9: generate<9>(out, std::cerr); break;
        case 10: generate<10>(out, std::cerr); break;
        default: std::cerr << "no " << n << " components\n"; return 1;
        }
    }
    out << "\n} // namespace Opm::EosKernels\n\n#endif\n";
    return 0;
}
