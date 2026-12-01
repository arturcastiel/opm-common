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
 * \brief Where a cold start tries the split before the stability test.
 *
 * A cold start (L outside [0, 1]) tries the split from its incoming ratios
 * first. From the ratios of a nearby split this proves a two-phase state
 * unstable without the stability test. Wilson's estimate knows nothing of
 * the state: a single phase would pay for the attempt and then run the
 * test anyway, so from Wilson's ratios the stability test runs directly.
 * CO2, methane and n-decane (Peng-Robinson) at 423.15 K: an undersaturated
 * liquid at 250 bar and a two-phase state at 75 bar.
 */
#include "config.h"

#define OPM_FLASH_STATISTICS 1
#define BOOST_TEST_MODULE PtFlashFlashFirstStart
#include <boost/test/unit_test.hpp>

#include <opm/material/constraintsolvers/FlashStatistics.hpp>
#include <opm/material/constraintsolvers/PTFlash.hpp>
#include <opm/material/constraintsolvers/PTFlashMethod.hpp>
#include <opm/material/densead/Evaluation.hpp>
#include <opm/material/fluidstates/CompositionalFluidState.hpp>
#include <opm/material/fluidsystems/GenericOilGasWaterFluidSystem.hpp>

#include <array>
#include <optional>

using Scalar = double;
constexpr int numComponents = 3;
using FluidSystem = Opm::GenericOilGasWaterFluidSystem<Scalar, numComponents, false>;
using PtFlash = Opm::PTFlash<Scalar, FluidSystem>;
using Evaluation = Opm::DenseAd::Evaluation<Scalar, numComponents>;
using FluidState = Opm::CompositionalFluidState<Evaluation, FluidSystem>;

namespace {

struct Fixture
{
    Fixture()
    {
        FluidSystem::init();
        using Param = FluidSystem::ComponentParam;
        FluidSystem::addComponent(Param{"CO2", 44.00e-3, 304.128, 73.773e5, 0.09412, 0.22394});
        FluidSystem::addComponent(Param{"C1", 16.04e-3, 190.564, 45.992e5, 0.09863, 0.01142});
        FluidSystem::addComponent(Param{"C10", 142.28e-3, 617.7, 21.03e5, 0.60980, 0.4884});
    }
};

constexpr Scalar temperature = 423.15;
constexpr std::array<Scalar, numComponents> z{0.1, 0.3, 0.6};

// The state a simulator flashes, with the derivatives of its primary
// variables (pressure, z0, z1); Wilson's ratios unless others are given.
FluidState state(const Scalar pressure,
                 const std::optional<std::array<Scalar, numComponents>>& K = std::nullopt)
{
    FluidState fs;
    const auto p = Evaluation::createVariable(pressure, 0);
    for (unsigned phaseIdx = 0; phaseIdx < FluidSystem::numPhases; ++phaseIdx) {
        fs.setPressure(phaseIdx, p);
    }
    fs.setTemperature(Evaluation(temperature));
    Evaluation last = 1.0;
    for (int compIdx = 0; compIdx < numComponents - 1; ++compIdx) {
        const auto zc = Evaluation::createVariable(z[compIdx], compIdx + 1);
        fs.setMoleFraction(compIdx, zc);
        last -= zc;
    }
    fs.setMoleFraction(numComponents - 1, last);
    for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
        fs.setKvalue(compIdx, K ? Evaluation((*K)[compIdx]) : fs.wilsonK_(compIdx, 0));
    }
    fs.setLvalue(-1.0);
    return fs;
}

bool flash(FluidState& fs)
{
    Opm::FlashStatistics::get().reset();
    return PtFlash::solve(fs, Opm::PTFlashMethod::SsiNewton, 1e-8, /*eosRegionIdx=*/0);
}

} // anonymous namespace

BOOST_GLOBAL_FIXTURE(Fixture);

BOOST_AUTO_TEST_CASE(SinglePhaseFromWilsonRatiosTestsStabilityDirectly)
{
    auto fs = state(250e5);
    BOOST_REQUIRE(flash(fs));
    BOOST_CHECK_EQUAL(Opm::getValue(fs.L()), 1.0);
    const auto& statistics = Opm::FlashStatistics::get();
    BOOST_CHECK_EQUAL(statistics.stabilityTests, 1);
    BOOST_CHECK_EQUAL(statistics.rachfordRiceSolves, 0);
    BOOST_CHECK_EQUAL(statistics.ssiIterations, 0);
}

BOOST_AUTO_TEST_CASE(TwoPhaseFromNearbySplitSkipsStabilityTest)
{
    constexpr Scalar pressure = 75e5;
    auto cold = state(pressure);
    BOOST_REQUIRE(!flash(cold));
    BOOST_CHECK_EQUAL(Opm::FlashStatistics::get().stabilityTests, 1);

    // The ratios of the split 1 bar higher, with L = -1 (the start a P-H
    // flash gives a trial near a converged one).
    auto nearby = state(pressure + 1e5);
    BOOST_REQUIRE(!flash(nearby));
    std::array<Scalar, numComponents> K{};
    for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
        K[compIdx] = Opm::getValue(nearby.K(compIdx));
    }
    auto warm = state(pressure, K);
    BOOST_REQUIRE(!flash(warm));
    BOOST_CHECK_EQUAL(Opm::FlashStatistics::get().stabilityTests, 0);

    const Scalar L = Opm::getValue(cold.L());
    BOOST_CHECK(L > 0.0 && L < 1.0);
    BOOST_CHECK_SMALL(Opm::getValue(warm.L()) - L, 1e-6);
    for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
        for (const auto phaseIdx : {FluidSystem::oilPhaseIdx, FluidSystem::gasPhaseIdx}) {
            BOOST_CHECK_SMALL(Opm::getValue(warm.moleFraction(phaseIdx, compIdx))
                                  - Opm::getValue(cold.moleFraction(phaseIdx, compIdx)),
                              1e-6);
        }
    }
}
