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
 * \brief The single-sided stability test of a cell in the shadow region
 *        (MemoryOptions::single_sided, approximate).
 *
 * The undersaturated oil of the 2D compositional decks (CO2, C1, C10 at
 * 0.1, 0.3, 0.6; no interaction coefficients) at 423.15 K is single-phase
 * above its bubble point near 110 bar; up to about 160 bar its vapour-like
 * trial ends at a stationary point above the tangent plane and its
 * liquid-like trial collapses onto the feed (Rasmussen et al. 2006: the
 * shadow region). With single_sided, the next test of such a cell grows
 * only the vapour-like trial, from that point: the same answer in fewer
 * steps. Below the bubble point the trial ends below the plane and the cell
 * is tested again in full: the same split.
 */
#include "config.h"

#define OPM_FLASH_STATISTICS 1

#define BOOST_TEST_MODULE PtFlashSingleSidedStability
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

FluidState cellState(const Scalar pressure, const std::array<Scalar, numComponents>& z,
                     const Scalar label)
{
    FluidState fs;
    const Evaluation p = Evaluation::createVariable(pressure, 0);
    for (unsigned phaseIdx = 0; phaseIdx < FluidSystem::numPhases; ++phaseIdx) {
        fs.setPressure(phaseIdx, p);
    }
    fs.setTemperature(temperature);
    Evaluation sum = 0.0;
    for (int compIdx = 0; compIdx < numComponents - 1; ++compIdx) {
        const Evaluation zc = Evaluation::createVariable(z[compIdx], compIdx + 1);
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
    long stabilityIterations;
    long oneSidedTests;
};

Flashed memoryFlash(FluidState fs, const PtFlash::Memory* last, PtFlash::Memory& next,
                    const bool single_sided)
{
    PtFlash::MemoryOptions options;
    options.warm_trials = true;
    options.single_sided = single_sided;
    auto& statistics = Opm::FlashStatistics::get();
    statistics.reset();
    const bool single = PtFlash::solve(fs, last, next, options, Opm::PTFlashMethod::SsiNewton,
                                       flashTolerance, 0);
    return {single, Opm::getValue(fs.L()), statistics.stabilityIterations,
            statistics.stabilityOneSidedTests};
}

// The first pressure of 115-155 bar where the test finds the feed
// single-phase with one trial at a stationary point and the other collapsed.
std::optional<Scalar> shadowPressure(PtFlash::Memory& memory)
{
    for (Scalar pressure = 115e5; pressure <= 155e5; pressure += 1e5) {
        const Flashed flashed
            = memoryFlash(cellState(pressure, feed, -1.0), nullptr, memory, true);
        if (flashed.single && memory.stable
            && memory.trials.stationary[0] != memory.trials.stationary[1]) {
            return pressure;
        }
    }
    return std::nullopt;
}

} // namespace

BOOST_GLOBAL_FIXTURE(Fixture);

BOOST_AUTO_TEST_CASE(ShadowCellGrowsOneTrial)
{
    PtFlash::Memory memory;
    const auto pressure = shadowPressure(memory);
    BOOST_REQUIRE(pressure.has_value());
    const Flashed first = memoryFlash(cellState(*pressure, feed, -1.0), nullptr, memory, true);
    BOOST_REQUIRE(first.single);
    for (const Scalar move : {1e-4, 1e-3, 1e-2}) {
        BOOST_TEST_CONTEXT("relative move " << move)
        {
            const std::array<Scalar, numComponents> z{feed[0] * (1 - move), feed[1] * (1 + move),
                                                      1.0 - feed[0] * (1 - move) - feed[1] * (1 + move)};
            const Scalar next_pressure = *pressure * (1 - move);
            PtFlash::Memory warm_next, one_sided_next;
            const Flashed warm
                = memoryFlash(cellState(next_pressure, z, first.L), &memory, warm_next, false);
            const Flashed one_sided
                = memoryFlash(cellState(next_pressure, z, first.L), &memory, one_sided_next, true);
            BOOST_CHECK_EQUAL(one_sided.single, warm.single);
            BOOST_CHECK_EQUAL(one_sided.L, warm.L);
            BOOST_CHECK_EQUAL(one_sided.oneSidedTests, 1);
            BOOST_CHECK_LT(one_sided.stabilityIterations, warm.stabilityIterations);
            BOOST_CHECK(one_sided_next.stable);
        }
    }
}

BOOST_AUTO_TEST_CASE(BelowTheBubblePointTheSameSplit)
{
    PtFlash::Memory memory;
    const auto pressure = shadowPressure(memory);
    BOOST_REQUIRE(pressure.has_value());
    const Flashed first = memoryFlash(cellState(*pressure, feed, -1.0), nullptr, memory, true);
    BOOST_REQUIRE(first.single);
    for (const Scalar next_pressure : {100e5, 90e5, 60e5}) {
        BOOST_TEST_CONTEXT("p " << next_pressure << " Pa")
        {
            PtFlash::Memory warm_next, one_sided_next;
            const Flashed warm
                = memoryFlash(cellState(next_pressure, feed, first.L), &memory, warm_next, false);
            const Flashed one_sided = memoryFlash(cellState(next_pressure, feed, first.L), &memory,
                                                  one_sided_next, true);
            BOOST_REQUIRE(!warm.single);
            BOOST_CHECK(!one_sided.single);
            BOOST_CHECK_EQUAL(one_sided.L, warm.L);
            BOOST_CHECK(!one_sided_next.stable);
        }
    }
}
