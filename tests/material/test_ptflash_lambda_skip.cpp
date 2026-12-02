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
 * \brief The skip of the stability test with the windows of the
 *        shadow-region method (MemoryOptions::lambda_skip, approximate).
 *
 * The undersaturated oil of the 2D compositional decks (CO2, C1, C10 at
 * 0.1, 0.3, 0.6; no interaction coefficients) at 423.15 K and 300 bar is far
 * above its bubble point: both stability trials collapse onto the feed (the
 * remote region). A cell there skips its next test while every relative move
 * of pressure, temperature and composition stays below a tenth of the
 * critical distance of its last tested state, and is tested again after a
 * larger move; without the rule the test of the first move is not skipped.
 */
#include "config.h"

#define OPM_FLASH_STATISTICS 1

#define BOOST_TEST_MODULE PtFlashLambdaSkip
#include <boost/test/unit_test.hpp>

#include <opm/material/constraintsolvers/FlashStatistics.hpp>
#include <opm/material/constraintsolvers/PTFlash.hpp>
#include <opm/material/constraintsolvers/PTFlashMethod.hpp>
#include <opm/material/densead/Evaluation.hpp>
#include <opm/material/fluidstates/CompositionalFluidState.hpp>
#include <opm/material/fluidsystems/GenericOilGasWaterFluidSystem.hpp>

#include <array>

using Scalar = double;
constexpr int numComponents = 3;
using FluidSystem = Opm::GenericOilGasWaterFluidSystem<Scalar, numComponents, false>;
using Evaluation = Opm::DenseAd::Evaluation<Scalar, numComponents>;
using FluidState = Opm::CompositionalFluidState<Evaluation, FluidSystem>;
using PtFlash = Opm::PTFlash<Scalar, FluidSystem>;

namespace {

constexpr Scalar temperature = 423.15;
constexpr Scalar flashTolerance = 1e-8;
constexpr std::array<Scalar, numComponents> feed{0.1, 0.3, 0.6};

struct Fixture
{
    Fixture()
    {
        using CP = FluidSystem::ComponentParam;
        FluidSystem::init();
        FluidSystem::addComponent(CP{"CO2", 44.00e-3, 304.128, 73.773e5, 0.09412, 0.22394});
        FluidSystem::addComponent(CP{"METHANE", 16.04e-3, 190.564, 45.992e5, 0.09863, 0.01142});
        FluidSystem::addComponent(CP{"DECANE", 142.28e-3, 617.7, 21.03e5, 0.60980, 0.4884});
        FluidSystem::setInteractionCoefficients({0.0, 0.0, 0.0});
    }
};

FluidState cellState(const Scalar pressure, const Scalar label)
{
    FluidState fs;
    const Evaluation p = Evaluation::createVariable(pressure, 0);
    for (unsigned phaseIdx = 0; phaseIdx < FluidSystem::numPhases; ++phaseIdx) {
        fs.setPressure(phaseIdx, p);
    }
    fs.setTemperature(temperature);
    Evaluation sum = 0.0;
    for (int compIdx = 0; compIdx < numComponents - 1; ++compIdx) {
        const Evaluation zc = Evaluation::createVariable(feed[compIdx], compIdx + 1);
        fs.setMoleFraction(compIdx, zc);
        sum += zc;
    }
    fs.setMoleFraction(numComponents - 1, 1.0 - sum);
    for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
        fs.setKvalue(compIdx, fs.wilsonK_(compIdx, 0));
    }
    fs.setLvalue(label);
    return fs;
}

struct Flashed
{
    bool single;
    Scalar L;
    long stabilityTests;
};

Flashed memoryFlash(const Scalar pressure, const Scalar label, const PtFlash::Memory* last,
                    PtFlash::Memory& next)
{
    PtFlash::MemoryOptions options;
    options.phase_memory = true;
    options.lambda_skip = true;
    auto fs = cellState(pressure, label);
    auto& statistics = Opm::FlashStatistics::get();
    statistics.reset();
    const bool single = PtFlash::solve(fs, last, next, options, Opm::PTFlashMethod::SsiNewton,
                                       flashTolerance, 0);
    return {single, Opm::getValue(fs.L()), statistics.stabilityTests};
}

} // namespace

BOOST_GLOBAL_FIXTURE(Fixture);

BOOST_AUTO_TEST_CASE(RemoteCellSkipsSmallMoves)
{
    PtFlash::Memory memory;
    const Flashed first = memoryFlash(300e5, -1.0, nullptr, memory);
    BOOST_REQUIRE(first.single);
    BOOST_REQUIRE(memory.stable);
    BOOST_REQUIRE(!memory.trials.stationary[0] && !memory.trials.stationary[1]);
    PtFlash::Memory next;
    const Flashed close = memoryFlash(300e5 * (1 - 1e-4), first.L, &memory, next);
    BOOST_CHECK(close.single);
    BOOST_CHECK_EQUAL(close.L, first.L);
    BOOST_CHECK_EQUAL(close.stabilityTests, 0);
    // The skip keeps the tested state as the reference of the next skip.
    BOOST_CHECK_EQUAL(next.pressure, memory.pressure);
    // A move above a tenth of the critical distance (at most one) is tested.
    PtFlash::Memory far_next;
    const Flashed far = memoryFlash(300e5 * (1 - 0.15), first.L, &memory, far_next);
    BOOST_CHECK(far.single);
    BOOST_CHECK_EQUAL(far.stabilityTests, 1);
}

BOOST_AUTO_TEST_CASE(WithoutTheRuleTheMoveIsTested)
{
    // The window of the collapsed trials without the rule is a hundredth of
    // a relative move in pressure: this one is tested.
    PtFlash::MemoryOptions options;
    options.phase_memory = true;
    PtFlash::Memory memory, next;
    auto first = cellState(300e5, -1.0);
    PtFlash::solve(first, nullptr, memory, options, Opm::PTFlashMethod::SsiNewton, flashTolerance, 0);
    BOOST_REQUIRE(memory.stable);
    auto fs = cellState(300e5 * (1 - 1e-2), Opm::getValue(first.L()));
    auto& statistics = Opm::FlashStatistics::get();
    statistics.reset();
    BOOST_CHECK(PtFlash::solve(fs, &memory, next, options, Opm::PTFlashMethod::SsiNewton,
                               flashTolerance, 0));
    BOOST_CHECK_EQUAL(statistics.stabilityTests, 1);
    // With the rule it is skipped.
    PtFlash::Memory lambda_next;
    const Flashed skipped = memoryFlash(300e5 * (1 - 1e-2), Opm::getValue(first.L()), &memory,
                                        lambda_next);
    BOOST_CHECK_EQUAL(skipped.stabilityTests, 0);
}
