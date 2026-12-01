#!/usr/bin/env python3
#
# This script generates opm/material/eos/CubicEOSDerivatives.hpp: the
# logarithms of the fugacity coefficients of the two-parameter cubic equation
# of state of CubicEOS, and their derivatives in the mole fractions of the
# phase and in its pressure, as straight-line code on plain numbers for each
# number of components.
#
# The equations are written once, below (EQUATIONS), as CubicEOSParams,
# CubicEOS and GenericOilGasWaterFluidSystem compute them. Every derivative is
# derived from them by sympy: the pressure dependence of the pure-component
# parameters from their definition, the derivatives of each equation in its
# arguments, the compressibility factor through its cubic by the implicit
# function theorem, and the chain rule through all of them. The common
# subexpressions are then eliminated (sympy.cse). When the equations change,
# change them here and run the script again; nothing is derived by hand.
#
# Usage: in the opm-common top-level source directory, run
#   ./bin/genCubicEOSDerivatives.py [--components 2,3,4,5,6,7,8,9,10] [--check]
#                                   [--output opm/material/eos/CubicEOSDerivatives.hpp]
# --check compares the generated expressions with derivatives by finite
# differences in 50-digit arithmetic (mpmath) at random states first, for up
# to six components.
# It needs python 3 with sympy (which brings mpmath).
#
import argparse
import random
import sys

import sympy as sp
from sympy.printing.cxx import CXX17CodePrinter
from sympy.printing.precedence import precedence

DEFAULT_COMPONENTS = [2, 3, 4, 5, 6, 7, 8, 9, 10]


# ---------------------------------------------------------------------------
# EQUATIONS
#
# 1. The pure-component parameters, CubicEOSParams::computePure_(), at the
#    reduced pressure p_r = p / p_c and temperature T_r = T / T_c of each
#    component:
#        A_i = Omega_a,i(T) p_r / T_r^2,   B_i = Omega_b,i p_r / T_r,
#        A_ij = sqrt(A_i A_j) (1 - k_ij).
#    Only their dependence on the pressure at a constant temperature is
#    needed; it is derived below as d ln(A_ij) / dp and d ln(B_i) / dp.
def pure_parameters(p, T):
    def component(i):
        pc, Tc, omega_b = sp.symbols(f"p_c{i} T_c{i} Omega_b{i}", positive=True)
        omega_a = sp.Function(f"Omega_a{i}", positive=True)(T)
        return omega_a * (p / pc) / (T / Tc)**2, omega_b * (p / pc) / (T / Tc)

    A_0, B_0 = component(0)
    A_1, _ = component(1)
    k_01 = sp.Symbol("k_01")
    A_01 = sp.sqrt(A_0 * A_1) * (1 - k_01)
    return A_01, B_0


# 2. The mixing rule, CubicEOSParams::updateMix(), for mole fractions in
#    [0, 1]:  A = sum_i sum_j x_i x_j A_ij,  B = sum_i x_i B_i.
def mixing_rule(x, a, b):
    n = len(x)
    A = sp.Add(*[x[i] * x[j] * a[i][j] for i in range(n) for j in range(n)])
    B = sp.Add(*[x[i] * b[i] for i in range(n)])
    return A, B


# 3. The cubic in the compressibility factor Z of CubicEOS::computeMolarVolume(),
#    whose root of the phase gives the molar volume; Z = p V / (R T).
def cubic(Z, A, B, m1, m2):
    return (Z**3 + ((m1 + m2 - 1) * B - 1) * Z**2
            + (A + m1 * m2 * B**2 - (m1 + m2) * B * (B + 1)) * Z
            - (A * B + m1 * m2 * B**2 * (B + 1)))


# 4. ln phi_i of CubicEOS::phaseFugacityTerms_() and
#    componentFugacityCoefficient_(), term by term as there, and the volume
#    translation exp(-s_i B_i) of GenericOilGasWaterFluidSystem; the
#    assignments are evaluated in this order.
def fugacity_terms(i, S_i, b_i, A, B, Z, m1, m2):
    return [
        ("negLogZB", -sp.log(Z - B)),
        ("Zm1", Z - 1),
        ("Lambda", sp.log((Z + m2 * B) / (Z + m1 * B))),
        ("beta", sp.Symbol("Lambda") * A / ((m1 - m2) * B)),
        ("twoOverA", 2 / A),
        (f"BiB{i}", b_i / B),
        (f"alpha{i}", sp.Symbol("negLogZB") + sp.Symbol(f"BiB{i}") * sp.Symbol("Zm1")),
        (f"gamma{i}", sp.Symbol("twoOverA") * S_i - sp.Symbol(f"BiB{i}")),
        (f"lnPhi{i}", sp.Symbol(f"alpha{i}") + sp.Symbol("beta") * sp.Symbol(f"gamma{i}")),
    ]


def translation(b_i, s_i):
    # ln of exp(-s_i B_i), which multiplies the coefficient of CubicEOS
    return -s_i * b_i
# ---------------------------------------------------------------------------


def pressure_rates():
    """d ln(A_ij)/dp and d ln(B_i)/dp at constant temperature, from equations 1."""
    p, T = sp.symbols("p T", positive=True)
    A_01, B_0 = pure_parameters(p, T)
    rates = []
    for parameter in (A_01, B_0):
        rate = sp.simplify(sp.diff(parameter, p) / parameter)
        if not rate.free_symbols <= {p, T}:
            sys.exit(f"the pressure rate {rate} of a pure-component parameter depends on "
                     "more than p and T: give it to the generated code as an input")
        rates.append(rate)
    return p, T, rates[0], rates[1]


def local_partial(expr, arg):
    """The derivative of one equation in one of its arguments, simplified where it
    is a rational function (the derivative of a logarithm, of the cubic)."""
    partial = sp.diff(expr, arg)
    if partial.has(sp.log):
        return partial
    return sp.factor(sp.cancel(partial))


class Model:
    """The equations for n components, with the derivatives of every quantity in
    every variable by the chain rule (forward mode, on expressions)."""

    def __init__(self, n):
        self.n = n
        self.p, self.T, self.rate_a, self.rate_b = pressure_rates()
        self.x = sp.symbols(f"x0:{n}")
        self.a = [[None] * n for _ in range(n)]
        for i in range(n):
            for j in range(i, n):
                # A_ij = A_ji: one symbol
                self.a[i][j] = self.a[j][i] = sp.Symbol(f"a{i}_{j}")
        self.b = sp.symbols(f"b0:{n}")
        self.s = sp.symbols(f"s0:{n}")
        self.A, self.B, self.Z, self.m1, self.m2 = sp.symbols("A B Z m1 m2")
        self.S = sp.symbols(f"S0:{n}")
        # sum_j A_ij x_j, the inner sum of the mixing rule and of ln phi_i
        self.S_eq = [sp.Add(*[self.a[i][j] * self.x[j] for j in range(n)]) for i in range(n)]
        self.A_eq, self.B_eq = mixing_rule(self.x, self.a, self.b)
        self.F = cubic(self.Z, self.A, self.B, self.m1, self.m2)

        # The assignments in order: name -> equation; the shared ones once.
        self.assignments = []
        seen = set()
        for i in range(n):
            for name, eq in fugacity_terms(i, self.S[i], self.b[i],
                                           self.A, self.B, self.Z, self.m1, self.m2):
                if name not in seen:
                    seen.add(name)
                    self.assignments.append((sp.Symbol(name), eq))
        self.lnPhi = [sp.Symbol(f"lnPhi{i}") for i in range(n)]
        self.total = [self.lnPhi[i] + translation(self.b[i], self.s[i]) for i in range(n)]

        # The derivatives of each equation in its arguments.
        self.partials = {sym: {arg: local_partial(eq, arg) for arg in eq.free_symbols}
                         for sym, eq in self.assignments}
        self.F_A = local_partial(self.F, self.A)
        self.F_B = local_partial(self.F, self.B)
        self.F_Z = local_partial(self.F, self.Z)
        # Where a derivative is one of these sums, it is written with its name.
        self.named = [(self.S_eq[i], self.S[i]) for i in range(n)]
        self.named += [(self.A_eq, self.A), (self.B_eq, self.B)]
        self.memo = {}

    def name(self, expr):
        expr = sp.factor_terms(sp.expand(expr))
        for eq, sym in self.named:
            expr = expr.subs(eq, sym)
        return expr

    @staticmethod
    def chain(expr, d):
        return sp.Add(*[sp.diff(expr, arg) * d[arg] for arg in expr.free_symbols
                        if d.get(arg, 0) != 0])

    def derivatives(self, variable):
        """d total_i / d variable for every component, variable a mole fraction or p."""
        if variable not in self.memo:
            self.memo[variable] = self.derivatives_(variable)
        return self.memo[variable]

    def derivatives_(self, variable):
        d = {xj: sp.Integer(1 if xj == variable else 0) for xj in self.x}
        if variable == self.p:
            for i in range(self.n):
                for j in range(i, self.n):
                    d[self.a[i][j]] = self.a[i][j] * self.rate_a
                d[self.b[i]] = self.b[i] * self.rate_b
        for i in range(self.n):
            d[self.S[i]] = self.name(self.chain(self.S_eq[i], d))
        d[self.A] = self.name(self.chain(self.A_eq, d))
        d[self.B] = self.name(self.chain(self.B_eq, d))
        # The root of the cubic follows A and B: F_Z dZ + F_A dA + F_B dB = 0.
        d[self.Z] = -(self.F_A * d[self.A] + self.F_B * d[self.B]) / self.F_Z
        for sym, eq in self.assignments:
            d[sym] = sp.Add(*[partial * d[arg] for arg, partial in self.partials[sym].items()
                              if d.get(arg, 0) != 0])
        return [self.chain(self.total[i], d) for i in range(self.n)]


class Printer(CXX17CodePrinter):
    """C++ with small integer powers as products."""

    def _print_Pow(self, expr):
        if expr.exp.is_Integer and 2 <= abs(int(expr.exp)) <= 4:
            base = self.parenthesize(expr.base, precedence(expr))
            product = "*".join([base] * abs(int(expr.exp)))
            # parenthesised: the product has the precedence of a product, not of a power
            return f"({product})" if expr.exp > 0 else f"(1.0/({product}))"
        return super()._print_Pow(expr)

    def _print_Integer(self, expr):
        return f"{int(expr)}.0"


HEADER = """// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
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
 * \\file
 *
 * \\brief The logarithms of the fugacity coefficients of the two-parameter
 *        cubic equation of state of CubicEOS and their derivatives in the
 *        mole fractions of the phase and in its pressure, on plain numbers.
 *
 * lnPhiDerivatives<N, withComposition, withPressure>() takes the mole
 * fractions x_j of a phase (in [0, 1]), the pure-component parameters A_ij
 * (row-major, N x N) and B_i, the volume shifts s_i, the mixture parameters
 * A and B, the compressibility factor Z of the phase's root of the cubic
 * (above B, not at the volume floor), m1 and m2 of the equation and the
 * pressure p. It gives ln phi_i of CubicEOS, without the volume translation,
 * and, as asked for, d ln phi_i / d x_j (row-major, N x N) and
 * d ln phi_i / d p of the translated coefficient exp(-s_i B_i) phi_i, at a
 * constant temperature. available<N> says whether N components are
 * generated.
 *
 * \\attention THIS FILE GETS AUTOMATICALLY GENERATED BY THE
 *            "genCubicEOSDerivatives.py" SCRIPT FROM THE EQUATIONS WRITTEN
 *            THERE. DO NOT EDIT IT MANUALLY!
 */
#ifndef OPM_CUBIC_EOS_DERIVATIVES_HPP
#define OPM_CUBIC_EOS_DERIVATIVES_HPP

#include <cmath>

namespace Opm::CubicEOSDerivatives {

template <int numComponents>
inline constexpr bool available = false;

template <int numComponents, bool withComposition, bool withPressure>
void lnPhiDerivatives(const double* x, const double* a, const double* b, const double* s,
                      double A, double B, double Z, double m1, double m2, double p,
                      double* lnPhi, double* dx, double* dp);
"""

FOOTER = """
} // namespace Opm::CubicEOSDerivatives

#endif
"""


def generate(n, with_composition, with_pressure, model, printer):
    outputs, targets = [], []
    for i in range(n):
        outputs.append(model.lnPhi[i])
        targets.append(f"lnPhi[{i}]")
    if with_composition:
        for j in range(n):
            column = model.derivatives(model.x[j])
            for i in range(n):
                outputs.append(column[i])
                targets.append(f"dx[{i * n + j}]")
    if with_pressure:
        column = model.derivatives(model.p)
        for i in range(n):
            outputs.append(column[i])
            targets.append(f"dp[{i}]")
    replacements, reduced = sp.cse(outputs, symbols=sp.numbered_symbols("t"), order="none")

    # The inputs and the assignments that the code reads, in their order.
    used = set()
    for expr in [e for _, e in replacements] + reduced:
        used |= expr.free_symbols
    assignments = []
    needed = set(used)
    for sym, eq in reversed(model.assignments):
        if sym in needed or sym in model.lnPhi:
            assignments.append((sym, eq))
            needed |= eq.free_symbols
    assignments.reverse()
    needed |= {S for S in model.S if any(S in eq.free_symbols for _, eq in assignments)}
    for sym, eq in zip(model.S, model.S_eq):
        if sym in needed:
            needed |= eq.free_symbols

    lines = []
    flags = f"{n}, {'true' if with_composition else 'false'}, {'true' if with_pressure else 'false'}"
    lines.append("")
    lines.append("template <>")
    lines.append(f"inline void lnPhiDerivatives<{flags}>(")
    lines.append("    [[maybe_unused]] const double* x, [[maybe_unused]] const double* a,")
    lines.append("    [[maybe_unused]] const double* b, [[maybe_unused]] const double* s,")
    lines.append("    [[maybe_unused]] const double A, [[maybe_unused]] const double B,")
    lines.append("    [[maybe_unused]] const double Z, [[maybe_unused]] const double m1,")
    lines.append("    [[maybe_unused]] const double m2, [[maybe_unused]] const double p,")
    lines.append("    [[maybe_unused]] double* lnPhi, [[maybe_unused]] double* dx,")
    lines.append("    [[maybe_unused]] double* dp)")
    lines.append("{")
    for i in range(n):
        if model.x[i] in needed:
            lines.append(f"    const double x{i} = x[{i}];")
    for i in range(n):
        for j in range(i, n):
            if model.a[i][j] in needed:
                lines.append(f"    const double a{i}_{j} = a[{i * n + j}];")
    for i in range(n):
        if model.b[i] in needed:
            lines.append(f"    const double b{i} = b[{i}];")
    for i in range(n):
        if model.s[i] in needed:
            lines.append(f"    const double s{i} = s[{i}];")
    for sym, eq in zip(model.S, model.S_eq):
        if sym in needed:
            lines.append(f"    const double {sym} = {printer.doprint(eq)};")
    for sym, eq in assignments:
        lines.append(f"    const double {sym} = {printer.doprint(eq)};")
    for sym, expr in replacements:
        lines.append(f"    const double {sym} = {printer.doprint(expr)};")
    for target, expr in zip(targets, reduced):
        lines.append(f"    {target} = {printer.doprint(expr)};")
    lines.append("}")
    ops = sum(sp.count_ops(e) for _, e in replacements) + sum(sp.count_ops(e) for e in reduced)
    return lines, ops


def check(model, states=10, seed=1):
    """The generated derivatives against central differences in 50 digits."""
    import mpmath
    mpmath.mp.dps = 50
    rng = random.Random(seed)
    n = model.n
    worst = 0.0
    columns = [model.derivatives(xj) for xj in model.x] + [model.derivatives(model.p)]
    unique_a = [model.a[i][j] for i in range(n) for j in range(i, n)]
    inputs = (list(model.x) + unique_a + list(model.b) + list(model.s)
              + [model.A, model.B, model.Z, model.m1, model.m2, model.p] + list(model.S)
              + [sym for sym, _ in model.assignments])
    functions = [sp.lambdify(inputs, column, modules="mpmath") for column in columns]
    for _ in range(states):
        x = [mpmath.mpf(rng.uniform(0.05, 1.0)) for _ in range(n)]
        total = sum(x)
        x = [xi / total for xi in x]
        Ai = [mpmath.mpf(rng.uniform(0.05, 3.0)) for _ in range(n)]
        a = [[mpmath.sqrt(Ai[i] * Ai[j]) * (1 - (0 if i == j else rng.uniform(0, 0.15)))
              for j in range(n)] for i in range(n)]
        for i in range(n):
            for j in range(i):
                a[i][j] = a[j][i]
        b = [mpmath.mpf(rng.uniform(0.01, 0.3)) for _ in range(n)]
        s = [mpmath.mpf(rng.uniform(-0.2, 0.2)) for _ in range(n)]
        m1, m2 = 1 + mpmath.sqrt(2), 1 - mpmath.sqrt(2)
        if rng.random() < 0.5:
            m1, m2 = mpmath.mpf(1), mpmath.mpf(0)
        p = mpmath.mpf(rng.uniform(1e5, 3e7))
        vapour = rng.random() < 0.5

        def state(xs, pressure):
            scale = pressure / p
            aa = [[a[i][j] * scale for j in range(n)] for i in range(n)]
            bb = [b[i] * scale for i in range(n)]
            A = sum(xs[i] * xs[j] * aa[i][j] for i in range(n) for j in range(n))
            B = sum(xs[i] * bb[i] for i in range(n))
            c = [1, (m1 + m2 - 1) * B - 1, A + m1 * m2 * B**2 - (m1 + m2) * B * (B + 1),
                 -(A * B + m1 * m2 * B**2 * (B + 1))]
            roots = [r.real for r in mpmath.polyroots(c, maxsteps=200, extraprec=200)
                     if abs(r.imag) < mpmath.mpf(10)**-30 and r.real > B]
            if not roots:
                return None
            Z = max(roots) if vapour else min(roots)
            return aa, bb, A, B, Z

        def ln_phi(xs, pressure):
            st = state(xs, pressure)
            if st is None:
                return None
            aa, bb, A, B, Z = st
            out = []
            for i in range(n):
                S = sum(aa[i][j] * xs[j] for j in range(n))
                lnphi = (bb[i] / B * (Z - 1) - mpmath.log(Z - B)
                         + A / ((m1 - m2) * B) * mpmath.log((Z + m2 * B) / (Z + m1 * B))
                         * (2 * S / A - bb[i] / B))
                out.append(lnphi - s[i] * bb[i])
            return out

        base = state(x, p)
        if base is None:
            continue
        aa, bb, A, B, Z = base
        values = {model.A: A, model.B: B, model.Z: Z, model.m1: m1, model.m2: m2, model.p: p}
        for i in range(n):
            values[model.x[i]] = x[i]
            values[model.b[i]] = b[i]
            values[model.s[i]] = s[i]
            values[model.S[i]] = sum(a[i][j] * x[j] for j in range(n))
            for j in range(i, n):
                values[model.a[i][j]] = a[i][j]
        # the assignments in order
        for sym, eq in model.assignments:
            value = eq.subs({k: v for k, v in values.items() if k in eq.free_symbols}).evalf(50)
            values[sym] = mpmath.mpf(str(value))
        h = mpmath.mpf(10)**-20
        arguments = [values[sym] for sym in inputs]
        for v, function in enumerate(functions):
            column = function(*arguments)
            if v < n:
                xp = list(x); xm = list(x)
                xp[v] += h; xm[v] -= h
                up, down = ln_phi(xp, p), ln_phi(xm, p)
                scale_h = h
            else:
                hp = p * h
                up, down = ln_phi(x, p + hp), ln_phi(x, p - hp)
                scale_h = hp
            if up is None or down is None:
                continue
            for i in range(n):
                numeric = (up[i] - down[i]) / (2 * scale_h)
                generated = mpmath.mpf(column[i])
                scale = max(abs(numeric), 1 / p if v == n else 1)
                worst = max(worst, float(abs(generated - numeric) / scale))
    return worst


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--components", default=",".join(map(str, DEFAULT_COMPONENTS)))
    parser.add_argument("--output", default="opm/material/eos/CubicEOSDerivatives.hpp")
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    components = [int(c) for c in args.components.split(",")]

    printer = Printer()
    body = [HEADER]
    report = []
    for n in components:
        model = Model(n)
        if args.check and n <= 6:
            worst = check(model)
            report.append(f"N = {n}: largest relative difference to 50-digit finite differences "
                          f"{worst:.2e}")
            if not worst < 1e-12:
                sys.exit("\n".join(report) + "\nCHECK FAILED")
        body.append(f"\ntemplate <>\ninline constexpr bool available<{n}> = true;")
        for with_composition, with_pressure in ((False, False), (True, False),
                                                (False, True), (True, True)):
            lines, ops = generate(n, with_composition, with_pressure, model, printer)
            body.extend(lines)
            report.append(f"N = {n}, composition {with_composition}, pressure {with_pressure}: "
                          f"{ops} operations")
    body.append(FOOTER)
    with open(args.output, "w") as out:
        out.write("\n".join(body))
    print("\n".join(report))
    print(f"wrote {args.output}")


if __name__ == "__main__":
    main()
