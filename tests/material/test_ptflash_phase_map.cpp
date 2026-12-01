// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
/*
  This file is part of the Open Porous Media project (OPM).

  OPM is free software: you can redistribute it and/or modify
  it under the terms of the GNU General Public License as published by
  the Free Software Foundation, either version 3 of the License, or
  (at your option) any later version.

  OPM is distributed in the hope that it will be useful,
  but WITHOUT ANY WARRANTY; without even the implied warranty of
  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
  GNU General Public License for more details.

  You should have received a copy of the GNU General Public License
  along with OPM.  If not, see <http://www.gnu.org/licenses/>.
*/
/*!
 * \file
 *
 * \brief The optional phase map of PTFlash (PTFlashTable): it keeps the
 *        phase state of the flash without it, answers from its boxes where
 *        they allow it, and keeps one table per thread.
 */
#include "config.h"

#define OPM_FLASH_STATISTICS 1

#define BOOST_TEST_MODULE PtFlashPhaseMap
#include <boost/test/unit_test.hpp>

#include <opm/material/constraintsolvers/FlashStatistics.hpp>
#include <opm/material/constraintsolvers/PTFlash.hpp>
#include <opm/material/constraintsolvers/PTFlashApproximations.hpp>
#include <opm/material/constraintsolvers/PTFlashMethod.hpp>
#include <opm/material/constraintsolvers/PTFlashTable.hpp>
#include <opm/material/densead/Evaluation.hpp>
#include <opm/material/fluidstates/CompositionalFluidState.hpp>
#include <opm/material/fluidsystems/GenericOilGasWaterFluidSystem.hpp>

#include <array>
#include <cmath>
#include <cstddef>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace {

using Scalar = double;
constexpr int numComponents = 3;
using FluidSystem = Opm::GenericOilGasWaterFluidSystem<Scalar, numComponents, false>;
// Pressure and the first two overall mole fractions, as in the simulator.
using Evaluation = Opm::DenseAd::Evaluation<Scalar, numComponents>;
using FluidState = Opm::CompositionalFluidState<Evaluation, FluidSystem>;
using Flash = Opm::PTFlash<Scalar, FluidSystem>;
using Table = Opm::PTFlashTable<Scalar, FluidSystem>;
using Composition = std::array<Scalar, numComponents>;
using Settings = Opm::PTFlashApproximations;

constexpr auto oilPhaseIdx = FluidSystem::oilPhaseIdx;
constexpr auto gasPhaseIdx = FluidSystem::gasPhaseIdx;
constexpr Scalar flashTolerance = 1e-8;

// CO2, methane and decane with the data of the simple compositional decks;
// the map off before and after each test.
struct Fixture
{
    Fixture()
    {
        using CompParam = typename FluidSystem::ComponentParam;
        FluidSystem::init();
        FluidSystem::addComponent(CompParam{"CO2", 44.0, 304.128, 73.773e5, 0.09412, 0.22394});
        FluidSystem::addComponent(CompParam{"C1", 16.04, 190.564, 45.992e5, 0.09863, 0.01142});
        FluidSystem::addComponent(CompParam{"C10", 142.28, 617.7, 21.03e5, 0.6098, 0.4884});
        Settings::get() = Settings{};
        Table::get().reset();
    }

    ~Fixture()
    {
        Settings::get() = Settings{};
        Table::get().reset();
    }
};

FluidState makeState(const Scalar pressure, const Scalar temperature, const Composition& z)
{
    FluidState fs;
    const auto p = Evaluation::createVariable(pressure, 0);
    fs.setPressure(oilPhaseIdx, p);
    fs.setPressure(gasPhaseIdx, p);
    fs.setTemperature(temperature);
    Evaluation last = 1.0;
    for (unsigned compIdx = 0; compIdx + 1 < numComponents; ++compIdx) {
        const auto zc = Evaluation::createVariable(z[compIdx], compIdx + 1);
        fs.setMoleFraction(compIdx, zc);
        last -= zc;
    }
    fs.setMoleFraction(numComponents - 1, last);
    for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
        fs.setKvalue(compIdx, fs.wilsonK_(compIdx, /*eosRegionIdx=*/0));
    }
    fs.setLvalue(-1.0);
    return fs;
}

bool solve(FluidState& fs)
{
    return Flash::solve(fs, Opm::PTFlashMethod::SsiNewton, flashTolerance, /*eosRegionIdx=*/0);
}

// A grid across the two-phase boundary of the feed below.
constexpr int gridSize = 12;
const Composition feed{0.2, 0.4, 0.4};

Scalar gridPressure(int ip)
{
    return (10.0 + 25.0 * ip) * 1e5;
}

Scalar gridTemperature(int it)
{
    return 300.0 + 25.0 * it;
}

// The answer of the map at a grid point against the flash without it: the
// same phase state and label, a two-phase answer to the flash tolerance.
void checkAgainstFlash(const FluidState& mapped, bool mappedSingle,
                       const FluidState& exact, bool exactSingle)
{
    BOOST_CHECK_EQUAL(mappedSingle, exactSingle);
    if (exactSingle) {
        BOOST_CHECK_EQUAL(Opm::getValue(mapped.L()), Opm::getValue(exact.L()));
        return;
    }
    BOOST_CHECK_SMALL(Opm::getValue(mapped.L()) - Opm::getValue(exact.L()), 1e-6);
    for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
        for (const auto phaseIdx : {oilPhaseIdx, gasPhaseIdx}) {
            BOOST_CHECK_SMALL(Opm::getValue(mapped.moleFraction(phaseIdx, compIdx))
                                  - Opm::getValue(exact.moleFraction(phaseIdx, compIdx)),
                              1e-6);
        }
    }
}

} // namespace

BOOST_FIXTURE_TEST_SUITE(PtFlashPhaseMap, Fixture)

// Off, the flash does not touch the map.
BOOST_AUTO_TEST_CASE(OffLeavesTheMapAlone)
{
    const std::size_t vertices = Table::get().vertices();
    const long answers = Table::get().count(Table::Outcome::SinglePhase)
        + Table::get().count(Table::Outcome::TwoPhaseStart)
        + Table::get().count(Table::Outcome::Flash);
    Opm::FlashStatistics::get().reset();
    FluidState fs = makeState(100e5, 400.0, feed);
    solve(fs);
    BOOST_CHECK_EQUAL(Table::get().vertices(), vertices);
    BOOST_CHECK_EQUAL(Table::get().count(Table::Outcome::SinglePhase)
                          + Table::get().count(Table::Outcome::TwoPhaseStart)
                          + Table::get().count(Table::Outcome::Flash),
                      answers);
    BOOST_CHECK_EQUAL(Opm::FlashStatistics::get().cacheHits, 0);
}

// The phase map gives the phase state of the flash without it on a grid
// across the two-phase boundary, two-phase answers to the flash tolerance,
// and answers from the map where its boxes allow it.
BOOST_AUTO_TEST_CASE(SkipKeepsThePhaseStateOfTheFlash)
{
    auto& statistics = Opm::FlashStatistics::get();
    long fromMap = 0;
    int twoPhase = 0;
    int singlePhase = 0;
    for (int ip = 0; ip < gridSize; ++ip) {
        for (int it = 0; it < gridSize; ++it) {
            const Scalar p = gridPressure(ip);
            const Scalar T = gridTemperature(it);
            Settings::get().table = Opm::PTFlashTableMode::Off;
            FluidState exact = makeState(p, T, feed);
            const bool exactSingle = solve(exact);
            Settings::get().table = Opm::PTFlashTableMode::Skip;
            FluidState mapped = makeState(p, T, feed);
            statistics.reset();
            const bool mappedSingle = solve(mapped);
            fromMap += statistics.cacheHits;
            checkAgainstFlash(mapped, mappedSingle, exact, exactSingle);
            if (exactSingle) {
                ++singlePhase;
            }
            else {
                ++twoPhase;
            }
        }
    }
    BOOST_CHECK_GT(twoPhase, 10);
    BOOST_CHECK_GT(singlePhase, 10);
    BOOST_CHECK_GT(fromMap, 50);
    BOOST_CHECK_GT(Table::get().count(Table::Outcome::SinglePhase), 0);
}

// A cell that comes in labelled single-phase (L = 0 or 1, as a simulator
// passes it) is answered from the map, without a stability test, where its
// box is single-phase.
BOOST_AUTO_TEST_CASE(SinglePhaseLabelIsAnsweredFromTheMap)
{
    Settings::get().table = Opm::PTFlashTableMode::Skip;
    auto& statistics = Opm::FlashStatistics::get();
    // An undersaturated liquid well inside the single-phase region.
    const Composition liquid{0.1, 0.2, 0.7};
    FluidState first = makeState(250e5, 423.15, liquid);
    BOOST_REQUIRE(solve(first));
    BOOST_REQUIRE_EQUAL(Opm::getValue(first.L()), 1.0);
    FluidState next = makeState(249e5, 423.15, liquid);
    next.setLvalue(1.0);
    statistics.reset();
    BOOST_CHECK(solve(next));
    BOOST_CHECK_EQUAL(Opm::getValue(next.L()), 1.0);
    BOOST_CHECK_EQUAL(statistics.stabilityTests, 0);
    BOOST_CHECK_EQUAL(statistics.cacheHits, 1);
}

// A box none of whose first queries the map answered is not asked again;
// a box that answered once is kept.
BOOST_AUTO_TEST_CASE(ABoxThatNeverAnswersIsGivenUp)
{
    Settings::get().table = Opm::PTFlashTableMode::Skip;
    Settings::get().negativeFlash = false;
    Settings::get().giveUpQueries = 4;
    auto& table = Table::get();
    table.prepare(Table::fingerprint(/*eosRegionIdx=*/0), feed);
    const auto negativeFlash = [](Scalar, Scalar, const auto&, const auto&, Scalar&, auto&) {
        return false;
    };
    const auto useful = [](Table::Phase) { return true; };
    std::array<Scalar, numComponents> lnK{};

    // Vertices of alternating labels: a mixed box, which the map cannot answer.
    int flashes = 0;
    const auto alternating = [&flashes](Scalar, Scalar, const auto&) {
        Table::Vertex vertex;
        vertex.phase = flashes++ % 2 == 0 ? Table::Phase::Vapour : Table::Phase::Liquid;
        return vertex;
    };
    Table::Location mixed;
    BOOST_REQUIRE(table.locate(100e5, 400.0, feed, mixed));
    for (int query = 0; query < 4; ++query) {
        BOOST_CHECK(table.evaluate(mixed, alternating, negativeFlash, useful, lnK)
                    == Table::Phase::Mixed);
        table.note(Table::Outcome::Flash);
    }
    BOOST_CHECK(table.evaluate(mixed, alternating, negativeFlash, useful, lnK)
                == Table::Phase::Unused);
    table.note(Table::Outcome::Flash);

    // Liquid vertices: answered once, then never given up.
    const auto liquid = [](Scalar, Scalar, const auto&) {
        Table::Vertex vertex;
        vertex.phase = Table::Phase::Liquid;
        return vertex;
    };
    Table::Location answering;
    BOOST_REQUIRE(table.locate(400e5, 400.0, feed, answering));
    BOOST_CHECK(table.evaluate(answering, liquid, negativeFlash, useful, lnK)
                == Table::Phase::Liquid);
    table.note(Table::Outcome::SinglePhase);
    for (int query = 0; query < 8; ++query) {
        BOOST_CHECK(table.evaluate(answering, liquid, negativeFlash, useful, lnK)
                    == Table::Phase::Liquid);
        table.note(Table::Outcome::Flash);
    }

    // Zero: every box is asked.
    Settings::get().giveUpQueries = 0;
    table.reset();
    table.prepare(Table::fingerprint(/*eosRegionIdx=*/0), feed);
    BOOST_REQUIRE(table.locate(100e5, 400.0, feed, mixed));
    for (int query = 0; query < 8; ++query) {
        BOOST_CHECK(table.evaluate(mixed, alternating, negativeFlash, useful, lnK)
                    == Table::Phase::Mixed);
        table.note(Table::Outcome::Flash);
    }
}

#ifdef _OPENMP
// Each thread fills and uses its own map: the answers of every thread agree
// with the flash without the map, and the threads' maps are distinct.
BOOST_AUTO_TEST_CASE(OneMapPerThread)
{
    constexpr int numPoints = gridSize * gridSize;
    std::vector<FluidState> exact(numPoints);
    std::vector<char> exactSingle(numPoints);
    for (int i = 0; i < numPoints; ++i) {
        exact[i] = makeState(gridPressure(i / gridSize), gridTemperature(i % gridSize), feed);
        exactSingle[i] = solve(exact[i]);
    }
    Settings::get().table = Opm::PTFlashTableMode::Skip;
    constexpr int numThreads = 4;
    std::vector<FluidState> mapped(numThreads * numPoints);
    std::vector<char> mappedSingle(numThreads * numPoints);
    std::vector<const Table*> tables(numThreads, nullptr);
    std::vector<std::size_t> vertices(numThreads, 0);
#pragma omp parallel num_threads(numThreads)
    {
        const int thread = omp_get_thread_num();
        for (int i = 0; i < numPoints; ++i) {
            const int k = thread * numPoints + i;
            mapped[k] = makeState(gridPressure(i / gridSize), gridTemperature(i % gridSize), feed);
            mappedSingle[k] = solve(mapped[k]);
        }
        tables[thread] = &Table::get();
        vertices[thread] = Table::get().vertices();
        Table::get().reset();
    }
    for (int thread = 0; thread < numThreads; ++thread) {
        BOOST_CHECK_GT(vertices[thread], 0u);
        for (int other = 0; other < thread; ++other) {
            BOOST_CHECK(tables[thread] != tables[other]);
        }
        for (int i = 0; i < numPoints; ++i) {
            const int k = thread * numPoints + i;
            checkAgainstFlash(mapped[k], mappedSingle[k], exact[i], exactSingle[i]);
        }
    }
}
#endif

BOOST_AUTO_TEST_SUITE_END()
