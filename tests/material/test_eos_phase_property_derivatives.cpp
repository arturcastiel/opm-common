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
 * \brief The phase properties a flash model takes after the flash, with their
 *        derivatives in the phase's mole fractions and pressure, from the
 *        generated code (phasePropertyDerivatives()): the translated molar
 *        volume, the compressibility factor of the root, the density and the
 *        LBC viscosity are those of the parameter cache and the fluid system
 *        with automatic derivatives, values and derivatives to round-off, for
 *        every equation of state, on liquid and vapour roots, with volume
 *        shifts and interaction coefficients; a mole fraction outside [0, 1]
 *        is left to automatic differentiation.
 */
#include "config.h"

#define BOOST_TEST_MODULE EosPhasePropertyDerivatives
#include <boost/test/unit_test.hpp>

#include <opm/material/Constants.hpp>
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
#include <type_traits>
#include <vector>

namespace {

using Scalar = double;
using EOSType = Opm::CompositionalConfig::EOSType;
using FluidSystem = Opm::GenericOilGasWaterFluidSystem<Scalar, 3, false>;
constexpr int numComponents = FluidSystem::numComponents;
constexpr unsigned eosRegionIdx = 0;
// the mole fractions, then the pressure
using Eval = Opm::DenseAd::Evaluation<Scalar, numComponents + 1>;
using Composition = std::array<Scalar, numComponents>;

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

// Both phases at the state; with derivatives, the mole fractions of each phase
// are the first variables and the pressure the last.
template <class Value>
Opm::CompositionalFluidState<Value, FluidSystem> fluidState(const State& state)
{
    Opm::CompositionalFluidState<Value, FluidSystem> fs;
    for (const auto phaseIdx : {FluidSystem::oilPhaseIdx, FluidSystem::gasPhaseIdx}) {
        Value pressure = state.pressure;
        if constexpr (!std::is_same_v<Value, Scalar>) {
            pressure = Value::createVariable(state.pressure, numComponents);
        }
        fs.setPressure(phaseIdx, pressure);
        for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
            Value moleFraction = state.composition[compIdx];
            if constexpr (!std::is_same_v<Value, Scalar>) {
                moleFraction = Value::createVariable(state.composition[compIdx], compIdx);
            }
            fs.setMoleFraction(phaseIdx, compIdx, moleFraction);
        }
    }
    fs.setTemperature(Value(state.temperature));
    return fs;
}

// The properties as a flash model computes them with automatic derivatives.
std::array<Eval, FluidSystem::numPhaseProperties> automatic(const State& state, unsigned phaseIdx)
{
    const auto fs = fluidState<Eval>(state);
    FluidSystem::ParameterCache<Eval> cache(eosRegionIdx);
    cache.updatePhase(fs, phaseIdx);
    const Scalar R = Opm::Constants<Scalar>::R;
    std::array<Eval, FluidSystem::numPhaseProperties> properties;
    properties[FluidSystem::correctedMolarVolumeIdx] = cache.correctedMolarVolume(phaseIdx);
    properties[FluidSystem::compressFactorIdx]
        = (cache.molarVolume(phaseIdx) * fs.pressure(phaseIdx)) / (R * fs.temperature(phaseIdx));
    properties[FluidSystem::densityIdx] = FluidSystem::density(fs, cache, phaseIdx);
    properties[FluidSystem::viscosityIdx] = FluidSystem::viscosity(fs, cache, phaseIdx);
    return properties;
}

} // anonymous namespace

BOOST_GLOBAL_FIXTURE(Fixture);

BOOST_AUTO_TEST_CASE(PropertiesAreThoseOfAutomaticDifferentiation)
{
    Scalar largestValue = 0.0;
    Scalar largestSlope = 0.0;
    for (const auto eos : eosTypes) {
        FluidSystem::setEosType(eos);
        for (const auto& state : states) {
            for (const unsigned phaseIdx : {FluidSystem::oilPhaseIdx, FluidSystem::gasPhaseIdx}) {
                BOOST_TEST_CONTEXT("EoS " << static_cast<int>(eos) << ", p = " << state.pressure
                                   << ", T = " << state.temperature << ", phase " << phaseIdx) {
                    const auto fs = fluidState<Scalar>(state);
                    FluidSystem::ParameterCache<Scalar> cache(eosRegionIdx);
                    cache.updatePhase(fs, phaseIdx);
                    FluidSystem::PhasePropertyValues values;
                    FluidSystem::PhasePropertySlopes slopes;
                    BOOST_REQUIRE(FluidSystem::phasePropertyDerivatives(fs, cache, phaseIdx,
                                                                         values, slopes));
                    const auto ad = automatic(state, phaseIdx);
                    for (int q = 0; q < FluidSystem::numPhaseProperties; ++q) {
                        const Scalar value = ad[q].value();
                        const Scalar valueDifference
                            = std::abs(values[q] - value) / std::abs(value);
                        largestValue = std::max(largestValue, valueDifference);
                        BOOST_CHECK_SMALL(valueDifference, 1e-12);
                        for (int j = 0; j <= numComponents; ++j) {
                            // a derivative relative to the property's own scale
                            // in that variable
                            const Scalar scale = std::max(
                                std::abs(ad[q].derivative(j)),
                                std::abs(value) / (j == numComponents ? state.pressure : 1.0));
                            const Scalar difference
                                = std::abs(slopes[q][j] - ad[q].derivative(j)) / scale;
                            largestSlope = std::max(largestSlope, difference);
                            BOOST_CHECK_SMALL(difference, 1e-10);
                        }
                    }
                }
            }
        }
    }
    FluidSystem::setEosType(EOSType::PR);
    BOOST_TEST_MESSAGE("largest relative difference to automatic differentiation: values "
                       << largestValue << ", derivatives " << largestSlope);
}

BOOST_AUTO_TEST_CASE(ClampedCompositionsAreLeftToAutomaticDifferentiation)
{
    const State state {50e5, 300.0, {-0.01, 0.6, 0.41}};
    const auto fs = fluidState<Scalar>(state);
    FluidSystem::ParameterCache<Scalar> cache(eosRegionIdx);
    cache.updatePhase(fs, FluidSystem::oilPhaseIdx);
    FluidSystem::PhasePropertyValues values;
    FluidSystem::PhasePropertySlopes slopes;
    BOOST_CHECK(!FluidSystem::phasePropertyDerivatives(fs, cache, FluidSystem::oilPhaseIdx,
                                                       values, slopes));
}
