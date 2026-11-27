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
#include <opm/material/densead/Evaluation.hpp>

#include <fmt/format.h>

#include <cmath>
#include <type_traits>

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
     * \param fs The fluid state holding the phase's pressure and temperature.
     * \param params The parameter cache holding \f$A\f$, \f$B\f$, \f$m_1\f$ and \f$m_2\f$.
     * \param phaseIdx The phase.
     * \param isGasPhase Whether to take the vapour root when there are three.
     */
    template <class FluidState, class Params>
    static typename FluidState::ValueType computeMolarVolume(const FluidState& fs,
                                                          Params& params,
                                                          unsigned phaseIdx,
                                                          bool isGasPhase)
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
        const Evaluation root = phaseRootWithDerivatives_(a1, a2, a3, a4, B, isGasPhase);

        // pick correct root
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

private:
    /*!
     * \brief The root of the EOS cubic that belongs to the phase.
     *
     * With three real roots the largest belongs to the vapour and the
     * smallest one above the covolume \f$B\f$ to the liquid; with one root
     * both phases share it. A root at or below B is not a phase: its volume
     * is unphysical and ln(Z - B) is undefined. The cubic is
     * -(1 + m1)(1 + m2) B^2 < 0 at Z = B, so either all three roots exceed B
     * or only the largest does; the middle root, which is unstable, is never
     * taken.
     */
    template <class Evaluation>
    static Evaluation phaseRoot_(const Evaluation& a1,
                                 const Evaluation& a2,
                                 const Evaluation& a3,
                                 const Evaluation& a4,
                                 const Evaluation& B,
                                 const bool isGasPhase)
    {
        Evaluation Z[3] = {0.0, 0.0, 0.0};
        // Only the root of the phase is computed: the largest for the vapour,
        // the smallest for the liquid unless it is at or below the covolume.
        int numSol = cubicExtremeRoot(Z, a1, a2, a3, a4, isGasPhase);
        if (numSol == 3 && !isGasPhase && !(Z[0] > B)) {
            numSol = cubicExtremeRoot(Z, a1, a2, a3, a4, /*largest=*/true);
        }
        // cubicRoots() returns one or three roots; with one, both phase
        // labels use it.
        if (numSol == 3) {
            return (isGasPhase || !(Z[0] > B)) ? Z[2] : Z[0];
        }
        return Z[0];
    }

    /*!
     * \brief phaseRoot_() with the derivatives of the root from the cubic.
     *
     * The root is found without derivatives, on an evaluation with a single
     * derivative that stays zero: its operations give the value the closed
     * form on the full evaluations gives, to the last bit. Its derivatives
     * follow from the implicit function theorem: \f$F(Z) = Z^3 + a_2 Z^2 +
     * a_3 Z + a_4 = 0\f$ gives \f$dZ = -(Z^2\,da_2 + Z\,da_3 + da_4) /
     * F'(Z)\f$, the derivatives of the closed-form root to round-off, without
     * carrying them through its roots and trigonometric functions. At a
     * double root, where \f$F'(Z) = 0\f$, the closed form decides.
     */
    template <class Evaluation>
    static Evaluation phaseRootWithDerivatives_(const Evaluation& a1,
                                                const Evaluation& a2,
                                                const Evaluation& a3,
                                                const Evaluation& a4,
                                                const Evaluation& B,
                                                const bool isGasPhase)
    {
        if constexpr (std::is_floating_point_v<Evaluation>) {
            return phaseRoot_(a1, a2, a3, a4, B, isGasPhase);
        }
        else {
            using Value = std::remove_cvref_t<decltype(scalarValue(a1))>;
            using ValueEval = DenseAd::Evaluation<Value, 1>;
            const Value root = phaseRoot_(ValueEval(scalarValue(a1)), ValueEval(scalarValue(a2)),
                                          ValueEval(scalarValue(a3)), ValueEval(scalarValue(a4)),
                                          ValueEval(scalarValue(B)), isGasPhase).value();
            const Value slope = (3 * root + 2 * scalarValue(a2)) * root + scalarValue(a3);
            if (scalarValue(a1) != 1.0 || !(slope != 0.0) || !std::isfinite(slope)) {
                return phaseRoot_(a1, a2, a3, a4, B, isGasPhase);
            }
            Evaluation Z = (root * root * a2 + root * a3 + a4) * (-1 / slope);
            Z.setValue(root);
            return Z;
        }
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
