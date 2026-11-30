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
#ifndef OPM_FUGACITY_DERIVATIVES_HPP
#define OPM_FUGACITY_DERIVATIVES_HPP

#include <opm/material/densead/Evaluation.hpp>

#include <array>
#include <type_traits>

#ifdef ENZYME_VERSION_MAJOR
// The entry points of the Enzyme compiler plugin, which replaces each call by
// the derivative of the function it names at compile time.
extern int enzyme_const;
extern int enzyme_dup;
extern int enzyme_dupv;
extern int enzyme_width;
template <typename Return, typename... Args>
Return __enzyme_fwddiff(void*, Args...);
#endif

namespace Opm {

/*!
 * \brief The fugacity coefficients of an oil or gas phase and the derivatives
 *        of their logarithms in the mole fractions of the phase [and in its
 *        pressure], from the fluid system's own parameter cache and
 *        fugacityCoefficient(): no derivative is written by hand.
 *
 * With the Enzyme compiler plugin loaded (clang -fplugin=ClangEnzyme-<n>.so),
 * the compiler differentiates the value-only evaluation in forward mode, all
 * directions at once. Otherwise the same evaluation runs on DenseAd
 * evaluations. Either way, an edit of the equation of state needs no edit
 * here.
 *
 * The evaluation reads the phase from a minimal fluid state, and the phase
 * index is a compile-time constant in it, so that the compiler keeps the
 * state and its derivatives in registers.
 */
template <class Scalar, class FluidSystem>
class FugacityDerivatives
{
    static constexpr int numComponents = FluidSystem::numComponents;

    struct Phase
    {
        Scalar temperature;
        unsigned eosRegionIdx;
    };

    // What the parameter cache and fugacityCoefficient() read of a phase.
    template <class Value>
    struct PhaseState
    {
        using ValueType = Value;

        const Value* composition_;
        const Value* pressure_;
        Value temperature_;

        const Value& moleFraction(unsigned, unsigned compIdx) const
        { return composition_[compIdx]; }
        const Value& pressure(unsigned) const
        { return *pressure_; }
        const Value& temperature(unsigned) const
        { return temperature_; }
        //! Only checked to be defined.
        Value averageMolarMass(unsigned) const
        { return Value(1.0); }
    };

public:
    using Coefficients = std::array<Scalar, numComponents>;
    using Derivatives = std::array<std::array<Scalar, numComponents>, numComponents>;

    /*!
     * \param fugacityCoefficients Receives the coefficient of component i at index i.
     * \param lnPhiDerivatives Receives \f$\partial \ln\phi_i / \partial x_j\f$ at [i][j],
     *                         unless it is null.
     * \param lnPhiPressureDerivatives Receives \f$\partial \ln\phi_i / \partial p\f$ at i,
     *                                 unless it is null.
     */
    template <class FluidState>
    static void compute(const FluidState& fluidState,
                        const unsigned eosRegionIdx,
                        const unsigned phaseIdx,
                        Coefficients& fugacityCoefficients,
                        Derivatives* lnPhiDerivatives,
                        Coefficients* lnPhiPressureDerivatives)
    {
        const Phase phase {Opm::getValue(fluidState.temperature(phaseIdx)), eosRegionIdx};
        Coefficients composition;
        for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
            composition[compIdx] = Opm::getValue(fluidState.moleFraction(phaseIdx, compIdx));
        }
        const Scalar pressure = Opm::getValue(fluidState.pressure(phaseIdx));

        if (phaseIdx == static_cast<unsigned>(FluidSystem::oilPhaseIdx)) {
            compute_<FluidSystem::oilPhaseIdx>(composition, pressure, phase, fugacityCoefficients,
                                              lnPhiDerivatives, lnPhiPressureDerivatives);
        }
        else {
            compute_<FluidSystem::gasPhaseIdx>(composition, pressure, phase, fugacityCoefficients,
                                              lnPhiDerivatives, lnPhiPressureDerivatives);
        }
    }

private:
    template <int phaseIdx>
    static void compute_(const Coefficients& composition,
                         const Scalar pressure,
                         const Phase& phase,
                         Coefficients& fugacityCoefficients,
                         Derivatives* lnPhiDerivatives,
                         Coefficients* lnPhiPressureDerivatives)
    {
        if (lnPhiDerivatives == nullptr && lnPhiPressureDerivatives == nullptr) {
            coefficients_<phaseIdx>(composition.data(), &pressure, fugacityCoefficients.data(), &phase);
            return;
        }
        // d phi_i / d u_k at [k][i]: u = (x_0 ... x_{N-1}, p); only the
        // directions asked for are differentiated.
        std::array<Coefficients, numComponents + 1> slopes {};
        if (lnPhiDerivatives == nullptr) {
            derivatives_<phaseIdx, false, true>(composition, pressure, phase,
                                                fugacityCoefficients, slopes);
        }
        else if (lnPhiPressureDerivatives == nullptr) {
            derivatives_<phaseIdx, true, false>(composition, pressure, phase,
                                                fugacityCoefficients, slopes);
        }
        else {
            derivatives_<phaseIdx, true, true>(composition, pressure, phase,
                                               fugacityCoefficients, slopes);
        }
        for (int i = 0; i < numComponents; ++i) {
            const Scalar inverse = 1.0 / fugacityCoefficients[i];
            if (lnPhiDerivatives != nullptr) {
                for (int j = 0; j < numComponents; ++j) {
                    (*lnPhiDerivatives)[i][j] = slopes[j][i] * inverse;
                }
            }
            if (lnPhiPressureDerivatives != nullptr) {
                (*lnPhiPressureDerivatives)[i] = slopes[numComponents][i] * inverse;
            }
        }
    }

    // The function that is differentiated: the coefficients of the phase from
    // its mole fractions and pressure, through the fluid system.
    template <int phaseIdx, class Value>
    static void coefficients_(const Value* composition,
                              const Value* pressure,
                              Value* fugacityCoefficients,
                              const Phase* phase)
    {
        const PhaseState<Value> fluidState {composition, pressure, Value(phase->temperature)};
        typename FluidSystem::template ParameterCache<Value> paramCache(phase->eosRegionIdx);
        paramCache.updatePhase(fluidState, phaseIdx);
        for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
            fugacityCoefficients[compIdx]
                = FluidSystem::fugacityCoefficient(fluidState, paramCache, phaseIdx, compIdx);
        }
    }

    // The slopes in the mole fractions [and the pressure], or in the pressure
    // only: slopes[j] for x_j, slopes[N] for p.
    template <int phaseIdx, bool withComposition, bool withPressure>
    static void derivatives_(const Coefficients& composition,
                             const Scalar pressure,
                             const Phase& phase,
                             Coefficients& fugacityCoefficients,
                             std::array<Coefficients, numComponents + 1>& slopes)
    {
        constexpr int numDirections = (withComposition ? numComponents : 0) + (withPressure ? 1 : 0);
        Coefficients* const firstSlope = &slopes[withComposition ? 0 : numComponents];
#ifdef ENZYME_VERSION_MAJOR
        void* const function = reinterpret_cast<void*>(coefficients_<phaseIdx, Scalar>);
        if constexpr (!withComposition) {
            // The composition with a zero tangent: marked constant instead,
            // the generated derivative takes it as its own tangent.
            const Coefficients compositionSeed {};
            const Scalar pressureSeed = 1.0;
            __enzyme_fwddiff<void>(function, enzyme_dup, composition.data(), compositionSeed.data(),
                                   enzyme_dup, &pressure, &pressureSeed,
                                   enzyme_dup, fugacityCoefficients.data(), firstSlope->data(),
                                   enzyme_const, &phase);
        }
        else {
            std::array<Coefficients, numDirections> compositionSeeds {};
            for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
                compositionSeeds[compIdx][compIdx] = 1.0;
            }
            if constexpr (withPressure) {
                std::array<Scalar, numDirections> pressureSeeds {};
                pressureSeeds[numComponents] = 1.0;
                __enzyme_fwddiff<void>(function, enzyme_width, numDirections,
                                       enzyme_dupv, sizeof(Coefficients), composition.data(),
                                       compositionSeeds[0].data(),
                                       enzyme_dupv, sizeof(Scalar), &pressure, pressureSeeds.data(),
                                       enzyme_dupv, sizeof(Coefficients), fugacityCoefficients.data(),
                                       firstSlope->data(),
                                       enzyme_const, &phase);
            }
            else {
                __enzyme_fwddiff<void>(function, enzyme_width, numDirections,
                                       enzyme_dupv, sizeof(Coefficients), composition.data(),
                                       compositionSeeds[0].data(),
                                       enzyme_const, &pressure,
                                       enzyme_dupv, sizeof(Coefficients), fugacityCoefficients.data(),
                                       firstSlope->data(),
                                       enzyme_const, &phase);
            }
        }
#else
        using Eval = DenseAd::Evaluation<Scalar, numDirections>;
        std::array<Eval, numComponents> compositionEval;
        for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
            if constexpr (withComposition) {
                compositionEval[compIdx] = Eval::createVariable(composition[compIdx], compIdx);
            }
            else {
                compositionEval[compIdx] = Eval(composition[compIdx]);
            }
        }
        Eval pressureEval(pressure);
        if constexpr (withPressure) {
            pressureEval = Eval::createVariable(pressure, numDirections - 1);
        }
        std::array<Eval, numComponents> coefficients;
        coefficients_<phaseIdx>(compositionEval.data(), &pressureEval, coefficients.data(), &phase);
        // Automatic differentiation divides by a constant through its
        // reciprocal: the coefficients come from the evaluation on values, so
        // that they are those of fugacityCoefficient() to the bit.
        coefficients_<phaseIdx>(composition.data(), &pressure, fugacityCoefficients.data(), &phase);
        for (int i = 0; i < numComponents; ++i) {
            for (int k = 0; k < numDirections; ++k) {
                firstSlope[k][i] = coefficients[i].derivative(k);
            }
        }
#endif
    }
};

} // namespace Opm

#endif // OPM_FUGACITY_DERIVATIVES_HPP
