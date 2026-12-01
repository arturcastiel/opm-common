// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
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
#ifndef CUBIC_EOS_HPP
#define CUBIC_EOS_HPP

#include <opm/common/ErrorMacros.hpp>
#include <opm/common/Exceptions.hpp>

#include <opm/material/Constants.hpp>
#include <opm/material/common/PolynomialUtils.hpp>
#include <opm/material/common/Valgrind.hpp>

#include <fmt/format.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <type_traits>

// Whether the closed-form root of the cubic of a phase is polished by
// Newton's method on values, see CubicEOS::computeMolarVolume().
#ifndef OPM_CUBIC_ROOT_POLISH
#define OPM_CUBIC_ROOT_POLISH 1
#endif

namespace Opm
{
/*!
 * \brief A two-parameter cubic equation of state in the common form
 *
 * \f[ p = \frac{RT}{V - b} - \frac{a}{(V + m_1 b)(V + m_2 b)}, \f]
 *
 * with the mixing rules and the constants \f$m_1, m_2\f$ of the chosen
 * equation (Peng-Robinson, Soave-Redlich-Kwong, ...) supplied by the
 * parameter cache. The cache carries the dimensionless
 * \f$A = a p / (RT)^2\f$ and \f$B = b p / (RT)\f$, in which the cubic is
 * solved for the compressibility factor \f$Z = pV/(RT)\f$.
 */
template<class Scalar, class FluidSystem>
class CubicEOS
{
    enum { numComponents = FluidSystem::numComponents };

    static constexpr Scalar R = Constants<Scalar>::R;

    // The fugacity coefficient is clamped so a vanishing mole fraction still
    // yields a usable fugacity; the molar volume is floored so that it stays
    // positive in an unphysical state.
    static constexpr Scalar maxFugacityCoefficient = 1e10;
    static constexpr Scalar minFugacityCoefficient = 1e-10;
    static constexpr Scalar minMolarVolume = 1e-7;

public:
    /*!
     * \brief The fugacity coefficient of a component in a phase.
     *
     * For the general two-parameter cubic,
     *
     * \f[ \ln \phi_i = \frac{B_i}{B}(Z - 1) - \ln(Z - B)
     *   + \frac{A}{(m_1 - m_2) B} \ln\frac{Z + m_2 B}{Z + m_1 B}
     *     \left( \frac{2 \sum_j x_j A_{ij}}{A} - \frac{B_i}{B} \right), \f]
     *
     * evaluated at the compressibility factor of the phase's cached molar
     * volume. A finite result is clamped to a wide range so that an extreme
     * intermediate state during a flash still yields a usable value.
     *
     * \throws NumericalProblem when \f$Z \le B\f$ or \f$\ln \phi_i\f$ is not finite.
     */
    template <class FluidState, class Params, class LhsEval = typename FluidState::ValueType>
    static LhsEval computeFugacityCoefficient(const FluidState& fs,
                                              const Params& params,
                                              unsigned phaseIdx,
                                              unsigned compIdx)
    {
        return componentFugacityCoefficient_(
            phaseFugacityTerms_<LhsEval>(fs, params, phaseIdx), fs, params, phaseIdx, compIdx);
    }

    /*!
     * \brief The fugacity coefficients of all components of a phase.
     *
     * The same values as computeFugacityCoefficient() for each component;
     * the terms that do not depend on the component, among them both
     * logarithms, are evaluated once for the phase.
     *
     * \param fugCoeffs Receives the coefficient of component i at index i.
     */
    template <class FluidState, class Params, class Coefficients>
    static void computeFugacityCoefficients(const FluidState& fs,
                                            const Params& params,
                                            unsigned phaseIdx,
                                            Coefficients& fugCoeffs)
    {
        using LhsEval = typename FluidState::ValueType;
        const auto terms = phaseFugacityTerms_<LhsEval>(fs, params, phaseIdx);
        for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
            fugCoeffs[compIdx] = componentFugacityCoefficient_(terms, fs, params, phaseIdx, compIdx);
        }
    }

    /*!
     * \brief The fugacity coefficients of all components of a phase, as
     *        computeFugacityCoefficient() gives them, and the derivatives
     *        of their logarithms in the mole fractions of the phase [and in
     *        its pressure], on values.
     *
     * The mole fractions are the independent variables, as automatic
     * differentiation in them gives: with \f$S_i = \sum_j A_{ij} x_j\f$,
     * \f$\partial A / \partial x_j = 2 S_j\f$ and
     * \f$\partial B / \partial x_j = B_j\f$, the compressibility factor follows
     * the cubic \f$F(Z, A, B) = 0\f$ of computeMolarVolume(),
     *
     * \f[ \frac{\partial Z}{\partial x_j}
     *   = -\frac{F_A\, \partial A / \partial x_j + F_B\, \partial B / \partial x_j}{F_Z}, \f]
     *
     * and \f$\partial \ln\phi_i / \partial x_j\f$ is the derivative of the
     * expression of computeFugacityCoefficient() term by term. As there, a
     * molar volume at its floor does not move, a mole fraction outside
     * \f$[0, 1]\f$ does not enter the mixing rule, and a coefficient at its
     * limits has no derivative.
     *
     * The pressure derivatives are at fixed temperature and composition:
     * \f$A_{ij}\f$ and \f$B_i\f$ are proportional to the pressure, so
     * \f$B_i / B\f$ and \f$2 S_i / A - B_i / B\f$ do not move, and
     * \f$\partial Z / \partial p = -(F_A A + F_B B) / (F_Z p)\f$, or \f$Z / p\f$
     * at the volume floor.
     *
     * \param fugCoeffs Receives the coefficient of component i at index i.
     * \param lnPhiDerivatives Receives \f$\partial \ln\phi_i / \partial x_j\f$
     *                         at [i][j], unless it is null.
     * \param lnPhiPressureDerivatives Receives \f$\partial \ln\phi_i / \partial p\f$
     *                                 at i, unless it is null.
     *
     * \throws NumericalProblem where computeFugacityCoefficient() does.
     */
    template <class FluidState, class Params, class Coefficients, class Derivatives>
    static void computeFugacityCoefficientsAndDerivatives(const FluidState& fs,
                                                          const Params& params,
                                                          unsigned phaseIdx,
                                                          Coefficients& fugCoeffs,
                                                          Derivatives* lnPhiDerivatives,
                                                          Coefficients* lnPhiPressureDerivatives = nullptr)
    {
        using Value = typename FluidState::ValueType;
        static_assert(std::is_floating_point_v<Value>,
                      "The derivatives are those of a value-only evaluation");

        const Value Vm = params.molarVolume(phaseIdx);
        const Value T = fs.temperature(phaseIdx);
        const Value p = fs.pressure(phaseIdx);
        const Value A = params.A(phaseIdx);
        const Value B = params.B(phaseIdx);
        const Value m1 = params.m1(phaseIdx);
        const Value m2 = params.m2(phaseIdx);
        const Value RT = R * T;
        const Value Z = p * Vm / RT;

        // The terms of computeFugacityCoefficient() common to all components,
        // in the same operations.
        std::array<Value, numComponents> S;
        for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
            S[compIdx] = 0.0;
            for (unsigned compJIdx = 0; compJIdx < numComponents; ++compJIdx) {
                S[compIdx] += params.aCache(phaseIdx, compIdx, compJIdx)
                    * fs.moleFraction(phaseIdx, compJIdx);
            }
        }
        const Value logZB = (Z > B) ? log(Z - B) : Value{0.0};
        const Value Lambda = log((Z + m2 * B) / (Z + m1 * B));
        const Value beta = Lambda * A / ((m1 - m2) * B);
        std::array<Value, numComponents> gamma;
        std::array<bool, numComponents> limited;
        for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
            const Value Bi_B = params.Bi(phaseIdx, compIdx) / B;
            const Value alpha = -logZB + Bi_B * (Z - 1);
            gamma[compIdx] = (2 / A) * S[compIdx] - Bi_B;
            const Value ln_phi = alpha + (beta * gamma[compIdx]);
            if (!(Z > B) || !std::isfinite(ln_phi)) {
                OPM_THROW_NOLOG(
                    NumericalProblem,
                    fmt::format("CubicEOS::computeFugacityCoefficientsAndDerivatives: no finite "
                                "fugacity coefficient for component {} in phase {} at p = {} and "
                                "T = {} (Z = {}, B = {}, A = {}, ln(phi) = {})",
                                compIdx, phaseIdx, p, T, Z, B, A, ln_phi));
            }
            const Value coefficient = exp(ln_phi);
            limited[compIdx] = coefficient > maxFugacityCoefficient
                || coefficient < minFugacityCoefficient;
            fugCoeffs[compIdx]
                = std::max(minFugacityCoefficient, std::min(maxFugacityCoefficient, coefficient));
        }
        if (lnPhiDerivatives == nullptr && lnPhiPressureDerivatives == nullptr) {
            return;
        }

        // The cubic of computeMolarVolume() and its partial derivatives.
        const Value c2 = (m1 + m2 - 1) * B - 1;
        const Value c1 = A + m1 * m2 * B * B - (m1 + m2) * B * (B + 1);
        const Value FZ = (3 * Z + 2 * c2) * Z + c1;
        const Value FA = Z - B;
        const Value FB = (m1 + m2 - 1) * Z * Z
            + (2 * m1 * m2 * B - (m1 + m2) * (2 * B + 1)) * Z - (A + m1 * m2 * (3 * B + 2) * B);
        const bool volumeAtFloor = !(Vm > minMolarVolume);
        const Value ZB = Z - B;
        const Value P1 = Z + m1 * B;
        const Value P2 = Z + m2 * B;
        const Value Delta = m1 - m2;

        if (lnPhiPressureDerivatives != nullptr) {
            const Value Zp = volumeAtFloor ? Z / p : -(FA * A + FB * B) / (FZ * p);
            const Value Bp = B / p;
            const Value LambdaP = (Zp + m2 * Bp) / P2 - (Zp + m1 * Bp) / P1;
            const Value betaP = A / (Delta * B) * LambdaP;
            const Value common = -(Zp - Bp) / ZB;
            for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
                (*lnPhiPressureDerivatives)[compIdx] = limited[compIdx]
                    ? Value{0.0}
                    : params.Bi(phaseIdx, compIdx) / B * Zp + common + betaP * gamma[compIdx];
            }
        }
        if (lnPhiDerivatives == nullptr) {
            return;
        }

        // The mixing rule takes the mole fractions in [0, 1].
        std::array<Value, numComponents> mixed;
        bool clamped = false;
        for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
            const Value x = fs.moleFraction(phaseIdx, compIdx);
            mixed[compIdx] = std::max(Value{0.0}, std::min(Value{1.0}, x));
            clamped = clamped || mixed[compIdx] != x;
        }

        const Value Zm1 = Z - 1;
        const Value invA = 1 / A;
        const Value invB = 1 / B;
        auto& derivatives = *lnPhiDerivatives;
        for (unsigned compJIdx = 0; compJIdx < numComponents; ++compJIdx) {
            // dA/dx_j and dB/dx_j of the mixing rule.
            Value Aj = 0.0;
            Value Bj = 0.0;
            if (mixed[compJIdx] == fs.moleFraction(phaseIdx, compJIdx)) {
                Value mixedS = S[compJIdx];
                if (clamped) {
                    mixedS = 0.0;
                    for (unsigned compKIdx = 0; compKIdx < numComponents; ++compKIdx) {
                        mixedS += params.aCache(phaseIdx, compJIdx, compKIdx) * mixed[compKIdx];
                    }
                }
                Aj = 2 * mixedS;
                Bj = params.Bi(phaseIdx, compJIdx);
            }
            const Value Zj = volumeAtFloor ? Value{0.0} : -(FA * Aj + FB * Bj) / FZ;
            const Value LambdaJ = (Zj + m2 * Bj) / P2 - (Zj + m1 * Bj) / P1;
            const Value betaJ = ((Aj * invB - A * Bj * invB * invB) * Lambda + A * invB * LambdaJ)
                / Delta;
            // The parts common to every component i.
            const Value common = -(Zj - Bj) / ZB;
            const Value perBi = Zj * invB - Bj * Zm1 * invB * invB + beta * Bj * invB * invB;
            const Value perS = -2 * beta * Aj * invA * invA;
            for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
                derivatives[compIdx][compJIdx] = limited[compIdx]
                    ? Value{0.0}
                    : common + params.Bi(phaseIdx, compIdx) * perBi + betaJ * gamma[compIdx]
                        + 2 * beta * invA * params.aCache(phaseIdx, compIdx, compJIdx)
                        + perS * S[compIdx];
            }
        }
    }

    /*!
     * \brief The molar volume of a phase from the cubic in \f$Z\f$.
     *
     * \f[ Z^3 + \big((m_1 + m_2 - 1) B - 1\big) Z^2
     *   + \big(A + m_1 m_2 B^2 - (m_1 + m_2) B (B + 1)\big) Z
     *   - \big(A B + m_1 m_2 B^2 (B + 1)\big) = 0. \f]
     *
     * With three real roots the largest belongs to the vapour and the
     * smallest one above the covolume \f$B\f$ to the liquid; with one root
     * both phases share it. The volume \f$V = Z R T / p\f$ then exceeds the
     * covolume; its floor only acts in an unphysical state.
     *
     * On values, \p lastRoot, unless null, holds the root of a nearby cubic,
     * the one the phase took last, or a value that is not positive: Newton's
     * method from it then gives the root the closed form takes, to round-off,
     * where it can tell that root apart, see rootFromNearbyRoot_(); the
     * closed form decides elsewhere. It receives the root taken.
     *
     * \param fs The fluid state holding the phase's pressure and temperature.
     * \param params The parameter cache holding \f$A\f$, \f$B\f$, \f$m_1\f$ and \f$m_2\f$.
     * \param phaseIdx The phase.
     * \param isGasPhase Whether to take the vapour root when there are three.
     * \param lastRoot The root of a nearby cubic of the phase, values only.
     */
    template <class FluidState, class Params>
    static typename FluidState::ValueType computeMolarVolume(const FluidState& fs,
                                                          Params& params,
                                                          unsigned phaseIdx,
                                                          bool isGasPhase,
                                                          [[maybe_unused]]
                                                          typename FluidState::ValueType* lastRoot
                                                          = nullptr)
    {
        Valgrind::CheckDefined(fs.temperature(phaseIdx));
        Valgrind::CheckDefined(fs.pressure(phaseIdx));

        using Evaluation = typename FluidState::ValueType;

        // extract variables
        const Evaluation& T = fs.temperature(phaseIdx);
        const Evaluation& p = fs.pressure(phaseIdx);
        const Evaluation& A = params.A(phaseIdx);
        const Evaluation& B = params.B(phaseIdx);
        const Evaluation& m1 = params.m1(phaseIdx);
        const Evaluation& m2 = params.m2(phaseIdx);

        // coefficients in cubic solver
        const Evaluation a1 = 1.0;  // cubic term
        const Evaluation a2 = (m1 + m2 - 1) * B - 1;  // quadratic term
        const Evaluation a3 = A + m1 * m2 * B * B - (m1 + m2) * B * (B + 1);  // linear term
        const Evaluation a4 = -A * B - m1 * m2 * B * B * (B + 1);  // constant term
        Valgrind::CheckDefined(a1);
        Valgrind::CheckDefined(a2);
        Valgrind::CheckDefined(a3);
        Valgrind::CheckDefined(a4);

        // root of cubic equation
        Evaluation Vm = 0;
        Valgrind::SetUndefined(Vm);
        Evaluation root = 0.0;
        bool fromLastRoot = false;
        if constexpr (std::is_floating_point_v<Evaluation>) {
            if (lastRoot != nullptr && *lastRoot > 0) {
                root = *lastRoot;
                fromLastRoot = rootFromNearbyRoot_(a2, a3, a4, B, isGasPhase, root);
            }
        }
        if (!fromLastRoot) {
            Evaluation Z[3] = {0.0, 0.0, 0.0};
            // Only the root of the phase is computed: the largest for the vapour,
            // the smallest for the liquid unless it is at or below the covolume.
            int numSol = cubicExtremeRoot(Z, a1, a2, a3, a4, isGasPhase);
            if (numSol == 3 && !isGasPhase && !(Z[0] > B)) {
                numSol = cubicExtremeRoot(Z, a1, a2, a3, a4, /*largest=*/true);
            }

            // pick correct root
            // cubicRoots() returns one or three roots; with one, both phase
            // labels use it.
            root = Z[0];
            if (numSol == 3) {
                // the EOS has three intersections with the pressure,
                // i.e. the molar volume of gas is the largest one and the
                // molar volume of liquid is the smallest one above the covolume.
                // A root at or below B is not a phase: its volume is unphysical
                // and ln(Z - B) is undefined. The cubic is -(1 + m1)(1 + m2) B^2 < 0
                // at Z = B, so either all three roots exceed B or only Z[2] does;
                // the middle root, which is unstable, is never taken.
                root = (isGasPhase || !(Z[0] > B)) ? Z[2] : Z[0];
            }
            if constexpr (OPM_CUBIC_ROOT_POLISH && std::is_floating_point_v<Evaluation>) {
                root = polishedRoot_(a2, a3, a4, root);
            }
        }
        if constexpr (std::is_floating_point_v<Evaluation>) {
            if (lastRoot != nullptr) {
                *lastRoot = root;
            }
        }
        const Evaluation RT_p = R * T / p;
        Vm = max(minMolarVolume, root * RT_p);

        Valgrind::CheckDefined(Vm);
        // The floor hides a NaN root behind minMolarVolume for plain scalars.
        // Throw a catchable NumericalProblem instead of aborting or
        // continuing with a meaningless volume.
        if (!std::isfinite(scalarValue(root)) || !std::isfinite(scalarValue(Vm))) {
            OPM_THROW_NOLOG(
                NumericalProblem,
                fmt::format("CubicEOS::computeMolarVolume: non-finite molar volume "
                            "for phase {} at p = {} and T = {} (Z = {}, A = {}, B = {})",
                            phaseIdx,
                            scalarValue(p),
                            scalarValue(T),
                            scalarValue(root),
                            scalarValue(A),
                            scalarValue(B)));
        }
        return Vm;

    }

    /*!
     * \brief The derivatives of the molar volume of computeMolarVolume() in
     *        the mole fractions of the phase and in its pressure, at fixed
     *        temperature, on values.
     *
     * The mole fractions are the independent variables, as in
     * computeFugacityCoefficientsAndDerivatives(): with
     * \f$S_j = \sum_k A_{jk} x_k\f$, \f$\partial A / \partial x_j = 2 S_j\f$ and
     * \f$\partial B / \partial x_j = B_j\f$. \f$A_{jk}\f$ and \f$B_j\f$ are
     * proportional to the pressure, so \f$\partial A / \partial p = A / p\f$
     * and \f$\partial B / \partial p = B / p\f$. The cubic
     * \f$F(Z, A, B) = 0\f$ of computeMolarVolume() gives
     *
     * \f[ dZ = -\frac{F_A\, dA + F_B\, dB}{F_Z}, \f]
     *
     * and \f$V = Z R T / p\f$ gives
     * \f$\partial V / \partial p = (R T / p)\, \partial Z / \partial p - V / p\f$.
     * These are the derivatives that solving the cubic on evaluations
     * carries through its closed form, to round-off. As there, a mole
     * fraction outside \f$[0, 1]\f$ does not enter the mixing rule, and a
     * molar volume at its floor does not move.
     *
     * \param volumeDerivatives Receives \f$\partial V / \partial x_j\f$ at j.
     * \param pressureDerivative Receives \f$\partial V / \partial p\f$.
     * \return Whether the derivatives exist: not where \f$F_Z\f$ vanishes, at
     *         a double root of the cubic, where the closed form decides.
     */
    template <class FluidState, class Params, class Derivatives>
    static bool computeMolarVolumeDerivatives(const FluidState& fs,
                                              const Params& params,
                                              unsigned phaseIdx,
                                              Derivatives& volumeDerivatives,
                                              typename FluidState::ValueType& pressureDerivative)
    {
        using Value = typename FluidState::ValueType;
        static_assert(std::is_floating_point_v<Value>,
                      "The derivatives are those of a value-only evaluation");

        const Value Vm = params.molarVolume(phaseIdx);
        if (!(Vm > minMolarVolume)) {
            for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
                volumeDerivatives[compIdx] = 0.0;
            }
            pressureDerivative = 0.0;
            return true;
        }

        const Value T = fs.temperature(phaseIdx);
        const Value p = fs.pressure(phaseIdx);
        const Value A = params.A(phaseIdx);
        const Value B = params.B(phaseIdx);
        const Value m1 = params.m1(phaseIdx);
        const Value m2 = params.m2(phaseIdx);
        const Value RT = R * T;
        const Value Z = p * Vm / RT;

        // The cubic of computeMolarVolume() and its partial derivatives.
        const Value c2 = (m1 + m2 - 1) * B - 1;
        const Value c1 = A + m1 * m2 * B * B - (m1 + m2) * B * (B + 1);
        const Value FZ = (3 * Z + 2 * c2) * Z + c1;
        if (!(FZ != 0.0) || !std::isfinite(FZ)) {
            return false;
        }
        const Value FA = Z - B;
        const Value FB = (m1 + m2 - 1) * Z * Z
            + (2 * m1 * m2 * B - (m1 + m2) * (2 * B + 1)) * Z - (A + m1 * m2 * (3 * B + 2) * B);
        const Value RT_p = RT / p;

        // The mixing rule takes the mole fractions in [0, 1].
        std::array<Value, numComponents> mixed;
        for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
            const Value x = fs.moleFraction(phaseIdx, compIdx);
            mixed[compIdx] = std::max(Value{0.0}, std::min(Value{1.0}, x));
        }
        for (unsigned compJIdx = 0; compJIdx < numComponents; ++compJIdx) {
            if (mixed[compJIdx] != fs.moleFraction(phaseIdx, compJIdx)) {
                volumeDerivatives[compJIdx] = 0.0;
                continue;
            }
            Value S = 0.0;
            for (unsigned compKIdx = 0; compKIdx < numComponents; ++compKIdx) {
                S += params.aCache(phaseIdx, compJIdx, compKIdx) * mixed[compKIdx];
            }
            const Value Aj = 2 * S;
            const Value Bj = params.Bi(phaseIdx, compJIdx);
            volumeDerivatives[compJIdx] = -RT_p * (FA * Aj + FB * Bj) / FZ;
        }
        pressureDerivative = -RT_p * (FA * A + FB * B) / (FZ * p) - Vm / p;
        return true;
    }

private:
    /*!
     * \brief A root of the cubic \f$Z^3 + a_2 Z^2 + a_3 Z + a_4\f$ from its
     *        closed form, corrected by Newton's method.
     *
     * The closed form subtracts quantities of the size of the coefficients,
     * so a root much smaller than them keeps only the digits the difference
     * leaves: the liquid root at a pressure of a few bar or less loses
     * several, at a hundred pascal half of them. A few Newton steps restore
     * them. A step is taken only where the cubic increases, as at the
     * extreme roots, and only as a correction, of at most 1e-6 of the root,
     * so that the root stays the one the closed form chose.
     */
    template <class Value>
    static Value polishedRoot_(const Value a2, const Value a3, const Value a4, Value Z)
    {
        constexpr int maxSteps = 3;
        constexpr Value maxCorrection = 1e-6;
        for (int step = 0; step < maxSteps; ++step) {
            const Value F = ((Z + a2) * Z + a3) * Z + a4;
            const Value slope = (3 * Z + 2 * a2) * Z + a3;
            if (!(slope > 0)) {
                break;
            }
            const Value dZ = F / slope;
            if (!(std::abs(dZ) <= maxCorrection * std::abs(Z))) {
                break;
            }
            Z -= dZ;
            if (std::abs(dZ) <= 4 * std::numeric_limits<Value>::epsilon() * std::abs(Z)) {
                break;
            }
        }
        return Z;
    }

    /*!
     * \brief The root of the cubic \f$Z^3 + a_2 Z^2 + a_3 Z + a_4\f$ of
     *        computeMolarVolume() that its closed form takes for the phase,
     *        by Newton's method from \p root, a root of a nearby cubic.
     *
     * The extreme roots are simple roots where the cubic increases. Newton
     * converges to one quadratically from nearby, the error e of a step
     * leaving at most \f$C e^2\f$ with \f$C = F'' / (2 F')\f$ at the root.
     * With the other roots at least a relative separation \f$\delta\f$ away,
     * \f$C \lesssim 1 / (\delta Z)\f$, so a step below
     * \f$\sqrt{\varepsilon \delta}\, Z\f$ leaves the root exact to round-off
     * \f$\varepsilon\f$. It is then taken
     * only where it is certainly the root the closed form takes. Dividing it
     * out leaves a quadratic: with complex roots it is the only real root;
     * with real ones it must be clearly the largest, for the vapour, and for
     * the liquid clearly the smallest and above the covolume \f$B\f$, or
     * clearly the largest with the smallest clearly below \f$B\f$. Near a
     * double root, between the others, or without convergence in a few
     * steps, the closed form decides.
     *
     * \return Whether \p root holds that root.
     */
    template <class Value>
    static bool rootFromNearbyRoot_(const Value a2,
                                    const Value a3,
                                    const Value a4,
                                    const Value B,
                                    const bool isGasPhase,
                                    Value& root)
    {
        constexpr int maxSteps = 8;
        // Roots closer than this, relative to their size, are not told apart.
        constexpr Value separation = 1e-5;
        const Value stepTolerance = std::sqrt(std::numeric_limits<Value>::epsilon() * separation);
        Value Z = root;
        bool converged = false;
        for (int step = 0; step < maxSteps && !converged; ++step) {
            const Value F = ((Z + a2) * Z + a3) * Z + a4;
            const Value slope = (3 * Z + 2 * a2) * Z + a3;
            if (!(slope > 0)) {
                return false;
            }
            const Value dZ = F / slope;
            Z -= dZ;
            converged = std::abs(dZ) <= stepTolerance * std::abs(Z);
        }
        if (!converged || !std::isfinite(Z) || !(Z > 0)) {
            return false;
        }

        // The quadratic Z'^2 + q1 Z' + q0 of the other two roots.
        const Value q1 = a2 + Z;
        const Value q0 = a3 + Z * q1;
        const Value discriminant = q1 * q1 - 4 * q0;
        if (!(std::abs(discriminant) > separation * separation * (q1 * q1 + 4 * std::abs(q0)))) {
            return false;
        }
        if (discriminant < 0) {
            root = Z;
            return true;
        }
        const Value width = std::sqrt(discriminant);
        const Value low = 0.5 * (-q1 - width);
        const Value high = 0.5 * (-q1 + width);
        const Value gap = separation * std::abs(Z);
        const Value covolumeGap = separation * std::abs(B);
        bool taken = false;
        if (Z > high + gap) {
            // The largest root: the vapour's, and the liquid's when the
            // smallest is at or below the covolume.
            taken = isGasPhase || low < B - covolumeGap;
        }
        else if (Z < low - gap) {
            // The smallest root: the liquid's when above the covolume.
            taken = !isGasPhase && Z > B + covolumeGap;
        }
        if (taken) {
            root = Z;
        }
        return taken;
    }

    //! The terms of \f$\ln \phi_i\f$ shared by all components of a phase.
    template <class LhsEval>
    struct PhaseFugacityTerms
    {
        LhsEval T; //!< temperature
        LhsEval p; //!< phase pressure
        LhsEval A; //!< \f$A\f$
        LhsEval B; //!< \f$B\f$
        LhsEval Z; //!< compressibility factor of the cached molar volume
        LhsEval negLogZB; //!< \f$-\ln(Z - B)\f$
        LhsEval Zm1; //!< \f$Z - 1\f$
        LhsEval beta; //!< \f$\frac{A}{(m_1 - m_2) B} \ln\frac{Z + m_2 B}{Z + m_1 B}\f$
        LhsEval twoOverA; //!< \f$2 / A\f$
    };

    template <class LhsEval, class FluidState, class Params>
    static PhaseFugacityTerms<LhsEval> phaseFugacityTerms_(const FluidState& fs,
                                                           const Params& params,
                                                           unsigned phaseIdx)
    {
        // note that we normalize the component mole fractions, so
        // that their sum is 100%. This increases numerical stability
        // considerably if the fluid state is not physical.

        // extract variables
        LhsEval Vm = params.molarVolume(phaseIdx);
        LhsEval T = fs.temperature(phaseIdx);
        LhsEval p = fs.pressure(phaseIdx); // molar volume in [bar]
        LhsEval A = params.A(phaseIdx);
        LhsEval B = params.B(phaseIdx);
        LhsEval m1 = params.m1(phaseIdx);
        LhsEval m2 = params.m2(phaseIdx);

        // Calculate the compressibility factor
        LhsEval RT = R * T;
        LhsEval Z = p * Vm / RT; // compressibility factor

        PhaseFugacityTerms<LhsEval> terms;
        terms.negLogZB = -log(Z - B);
        terms.Zm1 = Z - 1;
        terms.beta = log((Z + m2 * B) / (Z + m1 * B)) * A / ((m1 - m2) * B);
        terms.twoOverA = 2 / A;
        terms.T = T;
        terms.p = p;
        terms.A = A;
        terms.B = B;
        terms.Z = Z;
        return terms;
    }

    template <class LhsEval, class FluidState, class Params>
    static LhsEval componentFugacityCoefficient_(const PhaseFugacityTerms<LhsEval>& terms,
                                                 const FluidState& fs,
                                                 const Params& params,
                                                 unsigned phaseIdx,
                                                 unsigned compIdx)
    {
        LhsEval Bi = params.Bi(phaseIdx, compIdx);

        // Calculate Bi / B
        LhsEval Bi_B = Bi / terms.B;

        // calculate sum(A_ij * x_j)
        LhsEval A_s = 0.0;
        for (unsigned compJIdx = 0; compJIdx < numComponents; ++compJIdx) {
            A_s += params.aCache(phaseIdx, compIdx, compJIdx) * fs.moleFraction(phaseIdx, compJIdx);
        }

        // calculate fugacity coefficient
        LhsEval alpha;
        LhsEval gamma;
        LhsEval ln_phi;
        LhsEval fugCoeff;

        alpha = terms.negLogZB + Bi_B * terms.Zm1;
        gamma = terms.twoOverA * A_s - Bi_B;
        ln_phi = alpha + (terms.beta * gamma);

        // At or below the covolume ln(Z - B) is not finite, and the clamps
        // below would turn that into the bound for plain scalars but pass
        // NaN on for AD values. Throw a NumericalProblem instead.
        if (!(scalarValue(terms.Z) > scalarValue(terms.B)) || !std::isfinite(scalarValue(ln_phi))) {
            OPM_THROW_NOLOG(
                NumericalProblem,
                fmt::format("CubicEOS::computeFugacityCoefficient: no finite fugacity "
                            "coefficient for component {} in phase {} at p = {} and T = {} "
                            "(Z = {}, B = {}, A = {}, ln(phi) = {})",
                            compIdx,
                            phaseIdx,
                            scalarValue(terms.p),
                            scalarValue(terms.T),
                            scalarValue(terms.Z),
                            scalarValue(terms.B),
                            scalarValue(terms.A),
                            scalarValue(ln_phi)));
        }

        fugCoeff = exp(ln_phi);

        ////////
        // limit the fugacity coefficient to a reasonable range:
        //
        // on one side, we want the mole fraction to be at
        // least 10^-3 if the fugacity is at the current pressure
        //
        fugCoeff = min(maxFugacityCoefficient, fugCoeff);
        //
        // on the other hand, if the mole fraction of the component is 100%, we want the
        // fugacity to be at least 10^-3 Pa
        //
        fugCoeff = max(minFugacityCoefficient, fugCoeff);
        ///////////

        return fugCoeff;
    }

};  // class CubicEOS

}  // namespace Opm

#endif
