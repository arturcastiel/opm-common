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
 * \brief The parameter cache whose pure-component parameters carry only the
 *        derivatives they can have.
 *
 *        On values, for automatic derivatives in the phase compositions at a
 *        constant pressure and temperature:
 *        - its pure-component parameters are those of the cache on values,
 *          bit for bit;
 *        - the fugacity coefficients and their composition derivatives are
 *          those of the cache with automatic derivatives everywhere, to
 *          round-off, for every equation of state, on liquid and vapour
 *          roots, with volume shifts and interaction coefficients;
 *        - it refuses a pressure or a temperature with derivatives.
 *        In the pressure [and temperature] only, as the first variables of
 *        an evaluation in them and the compositions:
 *        - the coefficients and all their derivatives are those of the cache
 *          with automatic derivatives everywhere, bit for bit;
 *        - it refuses a pressure with a derivative in a composition variable.
 *        The flash takes these caches where the fluid system offers them, and
 *        the cache with automatic derivatives everywhere elsewhere.
 */
#include "config.h"

#define BOOST_TEST_MODULE EosPureOnValues
#include <boost/test/unit_test.hpp>

#include <opm/material/components/C1.hpp>
#include <opm/material/components/C10.hpp>
#include <opm/material/components/SimpleCO2.hpp>
#include <opm/material/constraintsolvers/PTFlash.hpp>
#include <opm/material/densead/Evaluation.hpp>
#include <opm/material/fluidstates/CompositionalFluidState.hpp>
#include <opm/material/fluidsystems/GenericOilGasWaterFluidSystem.hpp>

#include <opm/input/eclipse/EclipseState/Compositional/CompositionalConfig.hpp>

#include "flashTestFixtures.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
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

using AutomaticCache = FluidSystem::ParameterCache<Eval>;
using PureOnValuesCache = FluidSystem::ParameterCache<Eval, Scalar>;
using ValueCache = FluidSystem::ParameterCache<Scalar>;

// The flash's choice of parameter cache.
template <class System>
class ExposedPtFlash : public Opm::PTFlash<Scalar, System>
{
public:
    template <class Value, int numStateVariables>
    using Cache = typename decltype(Opm::PTFlash<Scalar, System>::template
                                        parameterCacheType_<Value, numStateVariables>())::type;
};
// Pressure [and temperature] first, then the compositions.
using StateEval = Opm::DenseAd::Evaluation<Scalar, numComponents + 2>;
using PressureEval = Opm::DenseAd::Evaluation<Scalar, 1>;
using PressureTemperatureEval = Opm::DenseAd::Evaluation<Scalar, 2>;
static_assert(std::is_same_v<ExposedPtFlash<FluidSystem>::Cache<Eval, 0>, PureOnValuesCache>);
static_assert(std::is_same_v<ExposedPtFlash<FluidSystem>::Cache<StateEval, 1>,
                             FluidSystem::ParameterCache<StateEval, PressureEval>>);
static_assert(std::is_same_v<ExposedPtFlash<FluidSystem>::Cache<StateEval, 2>,
                             FluidSystem::ParameterCache<StateEval, PressureTemperatureEval>>);
// Nothing to save where the evaluation has the state variables only.
static_assert(std::is_same_v<ExposedPtFlash<FluidSystem>::Cache<PressureEval, 1>,
                             FluidSystem::ParameterCache<PressureEval>>);
// A fluid system whose cache takes no type for the pure-component parameters.
using FixtureSystem = Opm::FlashTest::TwoComponentFluidSystem<Scalar>;
using FixtureEval = Opm::DenseAd::Evaluation<Scalar, 2>;
static_assert(std::is_same_v<ExposedPtFlash<FixtureSystem>::Cache<FixtureEval, 0>,
                             FixtureSystem::ParameterCache<FixtureEval>>);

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

// Nonzero volume shifts and interaction coefficients, so that every term
// takes part.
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
};

// Both phases at the state; the mole fractions of each phase are the
// variables of its derivatives, and the pressure the last with
// pressureVariable.
template <class Value>
Opm::CompositionalFluidState<Value, FluidSystem> fluidState(const State& state,
                                                            const bool pressureVariable = false)
{
    Opm::CompositionalFluidState<Value, FluidSystem> fs;
    for (const auto phaseIdx : {FluidSystem::oilPhaseIdx, FluidSystem::gasPhaseIdx}) {
        Value pressure = state.pressure;
        if constexpr (std::is_same_v<Value, Eval>) {
            if (pressureVariable) {
                pressure.setDerivative(numComponents - 1, 1.0);
            }
        }
        fs.setPressure(phaseIdx, pressure);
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

// Equal to round-off of the scale.
bool close(const Scalar a, const Scalar b, const Scalar scale, Scalar& largest)
{
    const Scalar difference = std::abs(a - b) / scale;
    largest = std::max(largest, difference);
    return difference <= 1e-12;
}

} // anonymous namespace

BOOST_GLOBAL_FIXTURE(Fixture);

BOOST_AUTO_TEST_CASE(PureParametersAreThoseOnValues)
{
    for (const auto eos : eosTypes) {
        FluidSystem::setEosType(eos);
        for (const auto& state : states) {
            auto fs = fluidState<Eval>(state);
            auto values = fluidState<Scalar>(state);
            PureOnValuesCache cache(eosRegionIdx);
            ValueCache valueCache(eosRegionIdx);
            for (const auto phaseIdx : {FluidSystem::oilPhaseIdx, FluidSystem::gasPhaseIdx}) {
                cache.updatePhase(fs, phaseIdx);
                valueCache.updatePhase(values, phaseIdx);
                for (int i = 0; i < numComponents; ++i) {
                    BOOST_CHECK_EQUAL(cache.Bi(phaseIdx, i), valueCache.Bi(phaseIdx, i));
                    for (int j = 0; j < numComponents; ++j) {
                        BOOST_CHECK_EQUAL(cache.aCache(phaseIdx, i, j),
                                          valueCache.aCache(phaseIdx, i, j));
                    }
                }
                // The mixture on values is that of the cache on values.
                BOOST_CHECK_EQUAL(cache.A(phaseIdx).value(), valueCache.A(phaseIdx));
                BOOST_CHECK_EQUAL(cache.B(phaseIdx).value(), valueCache.B(phaseIdx));
            }
        }
    }
    FluidSystem::setEosType(EOSType::PR);
}

BOOST_AUTO_TEST_CASE(CoefficientsAndDerivativesAsWithAutomaticPureParameters)
{
    Scalar largest = 0.0;
    int compared = 0;
    for (const auto eos : eosTypes) {
        FluidSystem::setEosType(eos);
        for (const auto& state : states) {
            auto fs = fluidState<Eval>(state);
            PureOnValuesCache cache(eosRegionIdx);
            AutomaticCache automaticCache(eosRegionIdx);
            for (const auto phaseIdx : {FluidSystem::oilPhaseIdx, FluidSystem::gasPhaseIdx}) {
                BOOST_TEST_CONTEXT("EOS " << static_cast<int>(eos) << ", phase " << phaseIdx
                                   << ", p = " << state.pressure << ", T = " << state.temperature) {
                    cache.updatePhase(fs, phaseIdx);
                    automaticCache.updatePhase(fs, phaseIdx);
                    for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
                        const Eval coefficient
                            = FluidSystem::fugacityCoefficient(fs, cache, phaseIdx, compIdx);
                        const Eval automatic = FluidSystem::fugacityCoefficient(
                            fs, automaticCache, phaseIdx, compIdx);
                        const Scalar scale = std::abs(automatic.value());
                        BOOST_CHECK(close(coefficient.value(), automatic.value(), scale, largest));
                        // The derivatives, relative to the larger of themselves
                        // and the coefficient.
                        for (int j = 0; j < numComponents; ++j) {
                            BOOST_CHECK(close(coefficient.derivative(j),
                                              automatic.derivative(j),
                                              std::max(scale, std::abs(automatic.derivative(j))),
                                              largest));
                        }
                        ++compared;
                    }
                }
            }
        }
    }
    FluidSystem::setEosType(EOSType::PR);
    BOOST_TEST_MESSAGE(compared << " coefficients with their derivatives, largest relative "
                       "difference " << largest);
}

BOOST_AUTO_TEST_CASE(RefusesPressureWithDerivatives)
{
    auto fs = fluidState<Eval>(states.front(), /*pressureVariable=*/true);
    PureOnValuesCache cache(eosRegionIdx);
    BOOST_CHECK_THROW(cache.updatePhase(fs, FluidSystem::oilPhaseIdx), std::logic_error);
    AutomaticCache automaticCache(eosRegionIdx);
    BOOST_CHECK_NO_THROW(automaticCache.updatePhase(fs, FluidSystem::oilPhaseIdx));
}

// A state whose pressure is the first variable, [the temperature the second,]
// and each phase's mole fractions the next ones.
template <int numStateVariables>
Opm::CompositionalFluidState<StateEval, FluidSystem> stateFirstFluidState(const State& state)
{
    Opm::CompositionalFluidState<StateEval, FluidSystem> fs;
    for (const auto phaseIdx : {FluidSystem::oilPhaseIdx, FluidSystem::gasPhaseIdx}) {
        fs.setPressure(phaseIdx, StateEval::createVariable(state.pressure, 0));
        for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
            fs.setMoleFraction(phaseIdx, compIdx,
                               StateEval::createVariable(state.composition[compIdx],
                                                         numStateVariables + compIdx));
        }
    }
    StateEval temperature = state.temperature;
    if (numStateVariables == 2) {
        temperature.setDerivative(1, 1.0);
    }
    fs.setTemperature(temperature);
    return fs;
}

template <int numStateVariables>
void checkStateFirst()
{
    using PureEval = Opm::DenseAd::Evaluation<Scalar, numStateVariables>;
    int compared = 0;
    for (const auto eos : eosTypes) {
        FluidSystem::setEosType(eos);
        for (const auto& state : states) {
            auto fs = stateFirstFluidState<numStateVariables>(state);
            FluidSystem::ParameterCache<StateEval, PureEval> cache(eosRegionIdx);
            FluidSystem::ParameterCache<StateEval> automaticCache(eosRegionIdx);
            for (const auto phaseIdx : {FluidSystem::oilPhaseIdx, FluidSystem::gasPhaseIdx}) {
                cache.updatePhase(fs, phaseIdx);
                automaticCache.updatePhase(fs, phaseIdx);
                for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
                    const StateEval coefficient
                        = FluidSystem::fugacityCoefficient(fs, cache, phaseIdx, compIdx);
                    const StateEval automatic
                        = FluidSystem::fugacityCoefficient(fs, automaticCache, phaseIdx, compIdx);
                    BOOST_CHECK_EQUAL(coefficient.value(), automatic.value());
                    for (int idx = 0; idx < StateEval::numVars; ++idx) {
                        BOOST_CHECK_EQUAL(coefficient.derivative(idx), automatic.derivative(idx));
                    }
                    ++compared;
                }
            }
        }
    }
    FluidSystem::setEosType(EOSType::PR);
    BOOST_TEST_MESSAGE(compared << " coefficients with " << numStateVariables
                       << " state variables, identical to the bit");
}

BOOST_AUTO_TEST_CASE(StateFirstCoefficientsAsWithAutomaticPureParameters)
{
    checkStateFirst<1>();
    checkStateFirst<2>();
}

BOOST_AUTO_TEST_CASE(RefusesPressureWithCompositionDerivatives)
{
    auto fs = stateFirstFluidState<1>(states.front());
    FluidSystem::ParameterCache<StateEval, PressureEval> cache(eosRegionIdx);
    BOOST_CHECK_NO_THROW(cache.updatePhase(fs, FluidSystem::oilPhaseIdx));
    auto pressure = fs.pressure(FluidSystem::oilPhaseIdx);
    pressure.setDerivative(2, 1.0);
    fs.setPressure(FluidSystem::oilPhaseIdx, pressure);
    BOOST_CHECK_THROW(cache.updatePhase(fs, FluidSystem::oilPhaseIdx), std::logic_error);
}
