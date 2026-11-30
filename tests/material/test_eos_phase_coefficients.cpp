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
 * \brief The fugacity coefficients of a phase at once,
 *        GenericOilGasWaterFluidSystem::fugacityCoefficients(), against
 *        fugacityCoefficient() component by component: the same values and
 *        derivatives, bit for bit, on values and with automatic derivatives,
 *        for every equation of state, on liquid and vapour roots, with
 *        volume shifts and interaction coefficients, and the same
 *        exception at the covolume.
 */
#include "config.h"

#define BOOST_TEST_MODULE EosPhaseCoefficients
#include <boost/test/unit_test.hpp>

#include <opm/material/components/C1.hpp>
#include <opm/material/components/C10.hpp>
#include <opm/material/components/SimpleCO2.hpp>
#include <opm/material/densead/Evaluation.hpp>
#include <opm/material/fluidstates/CompositionalFluidState.hpp>
#include <opm/material/fluidsystems/GenericOilGasWaterFluidSystem.hpp>

#include <opm/common/Exceptions.hpp>
#include <opm/input/eclipse/EclipseState/Compositional/CompositionalConfig.hpp>

#include <array>
#include <type_traits>
#include <vector>

namespace {

using Scalar = double;
using EOSType = Opm::CompositionalConfig::EOSType;
using FluidSystem = Opm::GenericOilGasWaterFluidSystem<Scalar, 3, false>;
constexpr int numComponents = FluidSystem::numComponents;
constexpr unsigned eosRegionIdx = 0;
// The pressure, then the mole fractions.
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

// Volume shifts on two components and none on the third, and interaction
// coefficients.
struct Fixture
{
    Fixture()
    {
        FluidSystem::init();
        registerComponent<Opm::SimpleCO2<Scalar>>(-0.08);
        registerComponent<Opm::C1<Scalar>>(0.0);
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

template <class Value>
Opm::CompositionalFluidState<Value, FluidSystem> fluidState(const State& state)
{
    Opm::CompositionalFluidState<Value, FluidSystem> fs;
    for (const auto phaseIdx : {FluidSystem::oilPhaseIdx, FluidSystem::gasPhaseIdx}) {
        Value pressure = state.pressure;
        if constexpr (std::is_same_v<Value, Eval>) {
            pressure = Eval::createVariable(state.pressure, 0);
        }
        fs.setPressure(phaseIdx, pressure);
        for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
            Value moleFraction = state.composition[compIdx];
            if constexpr (std::is_same_v<Value, Eval>) {
                moleFraction = Eval::createVariable(state.composition[compIdx], compIdx + 1);
            }
            fs.setMoleFraction(phaseIdx, compIdx, moleFraction);
        }
    }
    fs.setTemperature(Value(state.temperature));
    return fs;
}

bool identical(const Scalar a, const Scalar b)
{
    return a == b;
}

bool identical(const Eval& a, const Eval& b)
{
    bool same = a.value() == b.value();
    for (int idx = 0; idx < Eval::numVars; ++idx) {
        same = same && a.derivative(idx) == b.derivative(idx);
    }
    return same;
}

template <class Value>
void compare()
{
    int compared = 0;
    for (const auto eos : eosTypes) {
        FluidSystem::setEosType(eos);
        for (const auto& state : states) {
            auto fs = fluidState<Value>(state);
            typename FluidSystem::template ParameterCache<Value> cache(eosRegionIdx);
            for (const auto phaseIdx : {FluidSystem::oilPhaseIdx, FluidSystem::gasPhaseIdx}) {
                cache.updatePhase(fs, phaseIdx);
                std::array<Value, numComponents> coefficients;
                FluidSystem::fugacityCoefficients(fs, cache, phaseIdx, coefficients);
                for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
                    BOOST_CHECK(identical(coefficients[compIdx],
                                          FluidSystem::fugacityCoefficient(fs, cache, phaseIdx,
                                                                           compIdx)));
                    ++compared;
                }
            }
        }
    }
    FluidSystem::setEosType(EOSType::PR);
    BOOST_TEST_MESSAGE(compared << " coefficients identical to the bit");
}

} // anonymous namespace

BOOST_GLOBAL_FIXTURE(Fixture);

BOOST_AUTO_TEST_CASE(OnValues)
{
    compare<Scalar>();
}

BOOST_AUTO_TEST_CASE(WithDerivatives)
{
    compare<Eval>();
}

BOOST_AUTO_TEST_CASE(ThrowsAtTheCovolume)
{
    // A mixture parameter B at the compressibility factor has no finite ln(Z - B).
    auto fs = fluidState<Scalar>(states.front());
    FluidSystem::ParameterCache<Scalar> cache(eosRegionIdx);
    cache.updatePhase(fs, FluidSystem::oilPhaseIdx);
    auto params = cache;
    struct AtCovolume : public FluidSystem::ParameterCache<Scalar>
    {
        using Base = FluidSystem::ParameterCache<Scalar>;
        explicit AtCovolume(const Base& base)
            : Base(base)
        {
            // Z = p Vm / (R T) equal to B.
            const Scalar T = 300.0;
            const Scalar p = 50e5;
            this->Vm_[FluidSystem::oilPhaseIdx] = this->B(FluidSystem::oilPhaseIdx)
                * Opm::Constants<Scalar>::R * T / p;
        }
    };
    const AtCovolume atCovolume(params);
    std::array<Scalar, numComponents> coefficients;
    BOOST_CHECK_THROW(FluidSystem::fugacityCoefficients(fs, atCovolume, FluidSystem::oilPhaseIdx,
                                                        coefficients),
                      Opm::NumericalProblem);
    BOOST_CHECK_THROW(FluidSystem::fugacityCoefficient(fs, atCovolume, FluidSystem::oilPhaseIdx, 0),
                      Opm::NumericalProblem);
}
