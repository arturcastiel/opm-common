// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
/*
  Copyright 2026 Equinor ASA.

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
 * \brief The derivatives of the logarithms of the cubic equation-of-state
 *        fugacity coefficients in the phase mole fractions, as the fluid
 *        system gives them on values (differentiated by the compiler in a
 *        build with the Enzyme plugin, by automatic differentiation otherwise):
 *        - the coefficients are those of fugacityCoefficient(), bit for bit;
 *        - the derivatives are those automatic differentiation gives, to
 *          1e-10, for every equation of state, on liquid and vapour roots,
 *          also for a component absent from the phase, where the mixing rule
 *          clamps the mole fraction at 0;
 *        - so are the pressure derivatives, given with the same coefficients
 *          and the same composition derivatives to round-off, alone or not;
 *        - the mole-number derivatives formed from them are symmetric and
 *          satisfy the Gibbs-Duhem relation.
 */
#include "config.h"

#define BOOST_TEST_MODULE EosLnPhiDerivatives
#include <boost/test/unit_test.hpp>

#include <opm/material/components/C1.hpp>
#include <opm/material/components/C10.hpp>
#include <opm/material/components/SimpleCO2.hpp>
#include <opm/material/densead/Evaluation.hpp>
#include <opm/material/fluidstates/CompositionalFluidState.hpp>
#include <opm/material/fluidsystems/GenericOilGasWaterFluidSystem.hpp>

#include <opm/input/eclipse/EclipseState/Compositional/CompositionalConfig.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstring>
#include <type_traits>
#include <vector>

namespace {

using Scalar = double;
using EOSType = Opm::CompositionalConfig::EOSType;
using FluidSystem = Opm::GenericOilGasWaterFluidSystem<Scalar, 3, false>;
constexpr int numComponents = FluidSystem::numComponents;
constexpr unsigned eosRegionIdx = 0;
using Eval = Opm::DenseAd::Evaluation<Scalar, numComponents>;
using Composition = std::array<Scalar, numComponents>;
using Derivatives = std::array<std::array<Scalar, numComponents>, numComponents>;

template <class Component>
void registerComponent(const Scalar volumeShift)
{
    using CompParam = typename FluidSystem::ComponentParam;
    FluidSystem::addComponent(CompParam{Component::name(),
                                        Component::molarMass(),
                                        Component::criticalTemperature(),
                                        Component::criticalPressure(),
                                        Component::criticalVolume(),
                                        Component::acentricFactor(),
                                        volumeShift});
}

// Nonzero volume shifts and interaction coefficients, so that every term of
// the expressions takes part.
struct Fixture
{
    Fixture()
    {
        FluidSystem::init();
        registerComponent<Opm::SimpleCO2<Scalar>>(-0.08);
        registerComponent<Opm::C1<Scalar>>(-0.15);
        registerComponent<Opm::C10<Scalar>>(0.09);
        FluidSystem::setInteractionCoefficients({0.1, 0.1, 0.0411});
    }
};

bool sameBits(const double a, const double b)
{
    return std::memcmp(&a, &b, sizeof(double)) == 0;
}

const std::vector<EOSType> eosTypes {EOSType::PR, EOSType::PRCORR, EOSType::SRK, EOSType::RK};

// Pressure [Pa], temperature [K] and one composition, put in both phases: the
// liquid takes the smallest root and the vapour the largest.
struct State
{
    Scalar pressure;
    Scalar temperature;
    Composition composition;
};

const std::vector<State> states {
    {50e5, 300.0, {0.5, 0.3, 0.2}},
    {100e5, 350.0, {0.1, 0.8, 0.1}},
    {150e5, 423.15, {0.2, 0.4, 0.4}},
    {20e5, 280.0, {0.05, 0.05, 0.9}},
    {300e5, 450.0, {0.6, 0.3, 0.1}},
    {80e5, 250.0, {0.9, 0.05, 0.05}},
    {5e5, 400.0, {0.01, 0.98, 0.01}},
    {200e5, 400.0, {0.8, 0.2, 0.0}},
};

template <class Value>
Opm::CompositionalFluidState<Value, FluidSystem> fluidState(const State& state)
{
    Opm::CompositionalFluidState<Value, FluidSystem> fs;
    for (const auto phaseIdx : {FluidSystem::oilPhaseIdx, FluidSystem::gasPhaseIdx}) {
        fs.setPressure(phaseIdx, Value(state.pressure));
        for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
            Value moleFraction = state.composition[compIdx];
            if constexpr (std::is_same_v<Value, Eval>) {
                moleFraction = Eval::createVariable(state.composition[compIdx], compIdx);
            }
            fs.setMoleFraction(phaseIdx, compIdx, moleFraction);
        }
    }
    fs.setTemperature(Value(state.temperature));
    return fs;
}

// The coefficients and derivatives of one phase.
void analytic(const State& state,
              const unsigned phaseIdx,
              std::array<Scalar, numComponents>& coefficients,
              Derivatives& derivatives)
{
    const auto fs = fluidState<Scalar>(state);
    FluidSystem::fugacityCoefficientsAndDerivatives(
        fs, eosRegionIdx, phaseIdx, coefficients, &derivatives);
}

} // anonymous namespace

BOOST_GLOBAL_FIXTURE(Fixture);

BOOST_AUTO_TEST_CASE(DerivativesAreThoseOfAutomaticDifferentiation)
{
    Scalar largestDifference = 0.0;
    for (const auto eos : eosTypes) {
        FluidSystem::setEosType(eos);
        for (const auto& state : states) {
            for (const unsigned phaseIdx : {FluidSystem::oilPhaseIdx, FluidSystem::gasPhaseIdx}) {
                BOOST_TEST_CONTEXT("EoS " << static_cast<int>(eos) << ", p = " << state.pressure
                                   << ", T = " << state.temperature << ", phase " << phaseIdx) {
                    std::array<Scalar, numComponents> coefficients;
                    Derivatives derivatives;
                    analytic(state, phaseIdx, coefficients, derivatives);

                    auto fs = fluidState<Scalar>(state);
                    FluidSystem::ParameterCache<Scalar> cache(eosRegionIdx);
                    cache.updatePhase(fs, phaseIdx);

                    auto adFs = fluidState<Eval>(state);
                    FluidSystem::ParameterCache<Eval> adCache(eosRegionIdx);
                    adCache.updatePhase(adFs, phaseIdx);

                    for (int i = 0; i < numComponents; ++i) {
                        const Scalar reference
                            = FluidSystem::fugacityCoefficient(fs, cache, phaseIdx, i);
                        BOOST_CHECK(sameBits(coefficients[i], reference));
                        const Eval lnPhi
                            = log(FluidSystem::fugacityCoefficient(adFs, adCache, phaseIdx, i));
                        for (int j = 0; j < numComponents; ++j) {
                            const Scalar ad = lnPhi.derivative(j);
                            const Scalar difference = std::abs(derivatives[i][j] - ad)
                                / std::max(1.0, std::abs(ad));
                            largestDifference = std::max(largestDifference, difference);
                            BOOST_CHECK_SMALL(difference, 1e-10);
                        }
                    }
                }
            }
        }
    }
    FluidSystem::setEosType(EOSType::PR);
    BOOST_TEST_MESSAGE("composition derivatives: largest relative difference to automatic "
                       "differentiation "
                       << largestDifference);
}

BOOST_AUTO_TEST_CASE(PressureDerivativesAreThoseOfAutomaticDifferentiation)
{
    using PressureEval = Opm::DenseAd::Evaluation<Scalar, 1>;
    Scalar largestDifference = 0.0;
    for (const auto eos : eosTypes) {
        FluidSystem::setEosType(eos);
        for (const auto& state : states) {
            for (const unsigned phaseIdx : {FluidSystem::oilPhaseIdx, FluidSystem::gasPhaseIdx}) {
                BOOST_TEST_CONTEXT("EoS " << static_cast<int>(eos) << ", p = " << state.pressure
                                   << ", T = " << state.temperature << ", phase " << phaseIdx) {
                    std::array<Scalar, numComponents> reference;
                    Derivatives referenceDerivatives;
                    analytic(state, phaseIdx, reference, referenceDerivatives);

                    const auto fs = fluidState<Scalar>(state);
                    std::array<Scalar, numComponents> coefficients;
                    Derivatives derivatives;
                    std::array<Scalar, numComponents> pressureDerivatives;
                    FluidSystem::fugacityCoefficientsAndDerivatives(
                        fs, eosRegionIdx, phaseIdx, coefficients, &derivatives, &pressureDerivatives);
                    // Asked alone, the pressure derivatives are the same to round-off.
                    std::array<Scalar, numComponents> pressureOnly;
                    std::array<Scalar, numComponents> pressureOnlyCoefficients;
                    FluidSystem::fugacityCoefficientsAndDerivatives(
                        fs, eosRegionIdx, phaseIdx, pressureOnlyCoefficients,
                        static_cast<Derivatives*>(nullptr), &pressureOnly);

                    Opm::CompositionalFluidState<PressureEval, FluidSystem> adFs;
                    for (const auto phase : {FluidSystem::oilPhaseIdx, FluidSystem::gasPhaseIdx}) {
                        adFs.setPressure(phase, PressureEval::createVariable(state.pressure, 0));
                        for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
                            adFs.setMoleFraction(phase, compIdx, state.composition[compIdx]);
                        }
                    }
                    adFs.setTemperature(PressureEval(state.temperature));
                    FluidSystem::ParameterCache<PressureEval> adCache(eosRegionIdx);
                    adCache.updatePhase(adFs, phaseIdx);

                    for (int i = 0; i < numComponents; ++i) {
                        BOOST_CHECK(sameBits(coefficients[i], reference[i]));
                        // Asked with the pressure derivatives, the composition
                        // derivatives come from another differentiated
                        // evaluation: the same to round-off of the row.
                        Scalar rowScale = 0.0;
                        for (int j = 0; j < numComponents; ++j) {
                            rowScale = std::max(rowScale, std::abs(referenceDerivatives[i][j]));
                        }
                        for (int j = 0; j < numComponents; ++j) {
                            BOOST_CHECK_SMALL(derivatives[i][j] - referenceDerivatives[i][j],
                                              1e-12 * rowScale);
                        }
                        const PressureEval lnPhi
                            = log(FluidSystem::fugacityCoefficient(adFs, adCache, phaseIdx, i));
                        // p d ln phi / dp is dimensionless.
                        const Scalar ad = state.pressure * lnPhi.derivative(0);
                        const Scalar difference
                            = std::abs(state.pressure * pressureDerivatives[i] - ad)
                            / std::max(1.0, std::abs(ad));
                        largestDifference = std::max(largestDifference, difference);
                        BOOST_CHECK_SMALL(difference, 1e-10);
                        BOOST_CHECK(sameBits(pressureOnlyCoefficients[i], reference[i]));
                        BOOST_CHECK_SMALL(state.pressure * (pressureOnly[i] - pressureDerivatives[i]),
                                          1e-12 * std::max(1.0, std::abs(ad)));
                    }
                }
            }
        }
    }
    FluidSystem::setEosType(EOSType::PR);
    BOOST_TEST_MESSAGE("pressure derivatives: largest relative difference to automatic "
                       "differentiation "
                       << largestDifference);
}

BOOST_AUTO_TEST_CASE(MoleNumberDerivativesAreSymmetric)
{
    for (const auto eos : eosTypes) {
        FluidSystem::setEosType(eos);
        for (const auto& state : states) {
            for (const unsigned phaseIdx : {FluidSystem::oilPhaseIdx, FluidSystem::gasPhaseIdx}) {
                std::array<Scalar, numComponents> coefficients;
                Derivatives derivatives;
                analytic(state, phaseIdx, coefficients, derivatives);

                // n d ln phi_i / d n_j
                Derivatives moleNumber;
                for (int i = 0; i < numComponents; ++i) {
                    Scalar weighted = 0.0;
                    for (int k = 0; k < numComponents; ++k) {
                        weighted += state.composition[k] * derivatives[i][k];
                    }
                    for (int j = 0; j < numComponents; ++j) {
                        moleNumber[i][j] = derivatives[i][j] - weighted;
                    }
                }
                for (int i = 0; i < numComponents; ++i) {
                    Scalar gibbsDuhem = 0.0;
                    for (int j = 0; j < numComponents; ++j) {
                        BOOST_CHECK_SMALL(moleNumber[i][j] - moleNumber[j][i],
                                          1e-10 * std::max(1.0, std::abs(moleNumber[i][j])));
                        gibbsDuhem += state.composition[j] * moleNumber[j][i];
                    }
                    BOOST_CHECK_SMALL(gibbsDuhem, 1e-10);
                }
            }
        }
    }
    FluidSystem::setEosType(EOSType::PR);
}
