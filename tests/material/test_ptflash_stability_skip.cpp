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
 * \brief The optional skip of the stability test of a single-phase cell
 *        whose state stays close to that of its last test.
 *
 * The undersaturated oil of the 2D compositional decks (CO2, C1, C10 at
 * 0.1, 0.3, 0.6; no interaction coefficients) at 423.15 K and 250 bar is
 * far above its bubble point near 110 bar. A cell flashed again after a
 * small move skips the test and answers single phase with its label; the
 * state of the last test stays the reference, so moves add up until a test
 * runs again. A large move, unequal phase pressures, or the option off run
 * the test.
 */
#include "config.h"

#define OPM_FLASH_STATISTICS 1

#define BOOST_TEST_MODULE PtFlashStabilitySkip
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
constexpr Scalar pressure = 250e5;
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

FluidState cellState(const Scalar p_oil, const Scalar p_gas, const Scalar label)
{
    FluidState fs;
    fs.setPressure(FluidSystem::oilPhaseIdx, Evaluation::createVariable(p_oil, 0));
    fs.setPressure(FluidSystem::gasPhaseIdx, Evaluation::createVariable(p_gas, 0));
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

Flashed flash(FluidState fs, const PtFlash::Memory* last, PtFlash::Memory& next, const bool skip)
{
    PtFlash::MemoryOptions options;
    options.phase_memory = skip;
    auto& statistics = Opm::FlashStatistics::get();
    statistics.reset();
    const bool single = PtFlash::solve(fs, last, next, options, Opm::PTFlashMethod::SsiNewton,
                                       flashTolerance, 0);
    return {single, Opm::getValue(fs.L()), statistics.stabilityTests};
}

} // namespace

BOOST_GLOBAL_FIXTURE(Fixture);

BOOST_AUTO_TEST_CASE(SmallMovesSkipTheTestAndAddUp)
{
    PtFlash::Memory memory;
    const Flashed first = flash(cellState(pressure, pressure, -1.0), nullptr, memory, true);
    BOOST_REQUIRE(first.single);
    BOOST_REQUIRE(memory.stable);
    BOOST_CHECK_EQUAL(first.stabilityTests, 1);
    BOOST_CHECK_EQUAL(memory.pressure, pressure);

    // Moves of 1e-5 in pressure each, from the last state, not the tested one.
    PtFlash::Memory last = memory;
    long tests = 0;
    Scalar p = pressure;
    for (int step = 0; step < 2000 && tests == 0; ++step) {
        p *= 1 + 1e-5;
        PtFlash::Memory next;
        const Flashed flashed = flash(cellState(p, p, first.L), &last, next, true);
        BOOST_CHECK(flashed.single);
        BOOST_CHECK_EQUAL(flashed.L, first.L);
        tests += flashed.stabilityTests;
        if (flashed.stabilityTests == 0) {
            // The state of the test stays the reference.
            BOOST_CHECK_EQUAL(next.pressure, pressure);
        }
        else {
            BOOST_CHECK_EQUAL(next.pressure, p);
        }
        last = next;
    }
    // The first move skips; the moves add up until a test runs again.
    BOOST_CHECK_GT(p, pressure * (1 + 1.5e-5));
    BOOST_CHECK_EQUAL(tests, 1);
}

BOOST_AUTO_TEST_CASE(LargeMoveUnequalPressuresOrOffRunTheTest)
{
    PtFlash::Memory memory;
    const Flashed first = flash(cellState(pressure, pressure, -1.0), nullptr, memory, true);
    BOOST_REQUIRE(first.single);
    PtFlash::Memory next;
    BOOST_CHECK_EQUAL(flash(cellState(1.1 * pressure, 1.1 * pressure, first.L), &memory, next, true)
                          .stabilityTests,
                      1);
    BOOST_CHECK_EQUAL(flash(cellState(pressure, pressure * (1 + 1e-6), first.L), &memory, next, true)
                          .stabilityTests,
                      1);
    BOOST_CHECK_EQUAL(flash(cellState(pressure * (1 + 1e-6), pressure * (1 + 1e-6), first.L), &memory,
                            next, false)
                          .stabilityTests,
                      1);
}
