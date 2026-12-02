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
    Settings::get().shared = false;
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
    Settings::get().shared = true;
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

// One map for all threads: four threads flash the grid at once, each
// answer agrees with the flash without the map, and the map holds the
// vertices one thread alone flashes.
BOOST_AUTO_TEST_CASE(OneMapForAllThreads)
{
    constexpr int numPoints = gridSize * gridSize;
    std::vector<FluidState> exact(numPoints);
    std::vector<char> exactSingle(numPoints);
    for (int i = 0; i < numPoints; ++i) {
        exact[i] = makeState(gridPressure(i / gridSize), gridTemperature(i % gridSize), feed);
        exactSingle[i] = solve(exact[i]);
    }
    for (const auto mode : {Opm::PTFlashTableMode::Skip, Opm::PTFlashTableMode::Margin}) {
        Settings::get().table = mode;
        Table::get().reset();
        for (int i = 0; i < numPoints; ++i) {
            FluidState fs = makeState(gridPressure(i / gridSize), gridTemperature(i % gridSize), feed);
            solve(fs);
        }
        const std::size_t serialVertices = Table::get().vertices();
        Table::get().reset();
        constexpr int numThreads = 4;
        std::vector<FluidState> mapped(numThreads * numPoints);
        std::vector<char> mappedSingle(numThreads * numPoints);
        std::vector<const Table*> tables(numThreads, nullptr);
#pragma omp parallel num_threads(numThreads)
        {
            const int thread = omp_get_thread_num();
            // Each thread walks the grid from another point.
            for (int j = 0; j < numPoints; ++j) {
                const int i = (j + thread * numPoints / numThreads) % numPoints;
                const int k = thread * numPoints + i;
                mapped[k] = makeState(gridPressure(i / gridSize), gridTemperature(i % gridSize), feed);
                mappedSingle[k] = solve(mapped[k]);
            }
            tables[thread] = &Table::get();
        }
        BOOST_CHECK_EQUAL(Table::get().vertices(), serialVertices);
        for (int thread = 0; thread < numThreads; ++thread) {
            BOOST_CHECK(tables[thread] == tables[0]);
            for (int i = 0; i < numPoints; ++i) {
                const int k = thread * numPoints + i;
                checkAgainstFlash(mapped[k], mappedSingle[k], exact[i], exactSingle[i]);
            }
        }
    }
}
#endif

// Seed and Margin give the phase state, label and split of the flash on the
// grid across the boundary. Once the map is filled (second pass), Seed runs
// the stability test of every single-phase state, its trials started from
// the map; Margin answers some single phases without one.
BOOST_AUTO_TEST_CASE(SeedAndMarginKeepThePhaseStateOfTheFlash)
{
    auto& statistics = Opm::FlashStatistics::get();
    for (const auto mode : {Opm::PTFlashTableMode::Seed, Opm::PTFlashTableMode::Margin}) {
        Table::get().reset();
        for (int pass = 0; pass < 2; ++pass) {
            const long marginBefore = Table::get().count(Table::Outcome::MarginSingle);
            const long seededBefore = Table::get().count(Table::Outcome::Seeded);
            long started = 0;
            long tests = 0;
            int singlePhase = 0;
            for (int ip = 0; ip < gridSize; ++ip) {
                for (int it = 0; it < gridSize; ++it) {
                    const Scalar p = gridPressure(ip);
                    const Scalar T = gridTemperature(it);
                    Settings::get().table = Opm::PTFlashTableMode::Off;
                    FluidState exact = makeState(p, T, feed);
                    const bool exactSingle = solve(exact);
                    Settings::get().table = mode;
                    FluidState mapped = makeState(p, T, feed);
                    // As a simulator passes a cell found single-phase before.
                    if (exactSingle) {
                        mapped.setLvalue(exact.L());
                    }
                    statistics.reset();
                    const bool mappedSingle = solve(mapped);
                    started += statistics.startedTrials;
                    if (exactSingle) {
                        ++singlePhase;
                        tests += statistics.stabilityTests;
                    }
                    checkAgainstFlash(mapped, mappedSingle, exact, exactSingle);
                }
            }
            if (pass == 0) {
                continue;
            }
            BOOST_CHECK_GT(started, 0);
            BOOST_CHECK_GT(Table::get().count(Table::Outcome::Seeded), seededBefore);
            if (mode == Opm::PTFlashTableMode::Seed) {
                BOOST_CHECK_EQUAL(Table::get().count(Table::Outcome::MarginSingle), marginBefore);
                BOOST_CHECK_EQUAL(tests, singlePhase);
            }
            else {
                BOOST_CHECK_GT(Table::get().count(Table::Outcome::MarginSingle), marginBefore);
                BOOST_CHECK_LT(tests, singlePhase);
            }
        }
    }
}

// A trial started where the trials ended at a nearby vertex converges in
// fewer steps than from Wilson's ratios, to the same verdict: the
// undersaturated oil of the 2D decks (no interaction coefficients) above
// its bubble point, whose vapour-like trial ends away from the feed.
BOOST_AUTO_TEST_CASE(StartedTrialsTakeFewerSteps)
{
    FluidSystem::setInteractionCoefficients({0.0, 0.0, 0.0});
    const Composition oil{0.1, 0.3, 0.6};
    auto& statistics = Opm::FlashStatistics::get();
    long coldIterations = 0;
    long startedIterations = 0;
    long started = 0;
    int states = 0;
    for (int ip = 0; ip < 8; ++ip) {
        const Scalar p = (125.0 + 3.1 * ip) * 1e5;
        Settings::get().table = Opm::PTFlashTableMode::Off;
        FluidState cold = makeState(p, 423.15, oil);
        cold.setLvalue(1.0);
        statistics.reset();
        const bool coldSingle = solve(cold);
        coldIterations += statistics.stabilityIterations;
        Settings::get().table = Opm::PTFlashTableMode::Seed;
        // The vertices are flashed by this first call; count the second.
        FluidState fill = makeState(p, 423.15, oil);
        fill.setLvalue(1.0);
        solve(fill);
        FluidState mapped = makeState(p, 423.15, oil);
        mapped.setLvalue(1.0);
        statistics.reset();
        const bool mappedSingle = solve(mapped);
        startedIterations += statistics.stabilityIterations;
        started += statistics.startedTrials;
        BOOST_CHECK(coldSingle);
        BOOST_CHECK_EQUAL(mappedSingle, coldSingle);
        BOOST_CHECK_EQUAL(Opm::getValue(mapped.L()), Opm::getValue(cold.L()));
        ++states;
    }
    BOOST_CHECK_GT(started, 0);
    BOOST_CHECK_LT(startedIterations, coldIterations);
}

// Starts that a caller gives (a table over other axes) start the trials of
// the next flashes without a split: the vertex of the state itself gives a
// trial at its stationary point, which converges in fewer steps to the same
// answer; the trials still decide. Without the starts the flash is the
// cold one.
BOOST_AUTO_TEST_CASE(StartsFromACaller)
{
    FluidSystem::setInteractionCoefficients({0.0, 0.0, 0.0});
    const Composition oil{0.1, 0.3, 0.6};
    const Scalar p = 130e5;
    const Scalar T = 423.15;
    const auto vertex = Flash::tableVertex(p, T, oil, flashTolerance, /*eosRegionIdx=*/0);
    BOOST_REQUIRE(vertex.tested);
    BOOST_REQUIRE(vertex.trials.stationary[0]);
    BOOST_CHECK_GT(vertex.trials.distance[0], 0.0);
    BOOST_CHECK_GT(vertex.criticalDistance, 0.0);
    BOOST_CHECK_LE(vertex.criticalDistance, 1.0 + 1e-12);
    Table::Starts starts;
    starts.trial[0] = true;
    starts.lnK[0] = vertex.trials.lnK[0];
    auto& statistics = Opm::FlashStatistics::get();
    FluidState cold = makeState(p * 1.01, T, oil);
    cold.setLvalue(1.0);
    statistics.reset();
    const bool coldSingle = solve(cold);
    const long coldIterations = statistics.stabilityIterations;
    FluidState started = makeState(p * 1.01, T, oil);
    started.setLvalue(1.0);
    Table::useStarts(&starts);
    statistics.reset();
    const bool startedSingle = solve(started);
    Table::useStarts(nullptr);
    BOOST_CHECK_EQUAL(statistics.startedTrials, 1);
    BOOST_CHECK_LT(statistics.stabilityIterations, coldIterations);
    BOOST_CHECK(coldSingle);
    BOOST_CHECK_EQUAL(startedSingle, coldSingle);
    BOOST_CHECK_EQUAL(Opm::getValue(started.L()), Opm::getValue(cold.L()));
}

// The margin of a box: every vertex tested single-phase with one label, a
// trial at a stationary point at every vertex far enough from the feed for
// its spread, or collapsed at every vertex with critical distances above
// the margin.
BOOST_AUTO_TEST_CASE(TheMarginOfABox)
{
    Settings::get().table = Opm::PTFlashTableMode::Margin;
    Settings::get().negativeFlash = false;
    Settings::get().giveUpQueries = 0;
    auto& table = Table::get();
    const auto negativeFlash = [](Scalar, Scalar, const auto&, const auto&, Scalar&, auto&) {
        return false;
    };
    const auto useful = [](Table::Phase) { return true; };
    std::array<Scalar, numComponents> lnK{};
    struct Case
    {
        Scalar lowest;      // distance of the vapour-like trial at the first vertex
        Scalar others;      // at the other vertices
        bool collapsed;     // both trials collapsed at every vertex
        Scalar critical;
        bool clear;
    };
    const Case cases[] = {
        {0.30, 0.35, false, 0.5, true},    // far, little spread
        {0.005, 0.35, false, 0.5, false},  // below the margin
        {0.05, 0.35, false, 0.5, false},   // above the margin, below its spread
        {0.0, 0.0, true, 0.5, true},       // collapsed, far from critical
        {0.0, 0.0, true, 0.02, false},     // collapsed, near critical
    };
    for (const Case& c : cases) {
        table.reset();
        table.prepare(Table::fingerprint(/*eosRegionIdx=*/0), feed);
        int flashes = 0;
        const auto vertexFlash = [&](Scalar, Scalar, const auto&) {
            Table::Vertex vertex;
            vertex.phase = Table::Phase::Liquid;
            vertex.L = 1.0;
            vertex.tested = true;
            vertex.criticalDistance = c.critical;
            if (!c.collapsed) {
                vertex.trials.stationary = {true, false};
                vertex.trials.distance[0] = flashes == 0 ? c.lowest : c.others;
                vertex.trials.lnK[0] = {0.5, 1.0, -2.0};
            }
            ++flashes;
            return vertex;
        };
        Table::Location location;
        BOOST_REQUIRE(table.locate(300e5, 400.0, feed, location));
        Table::Starts starts;
        BOOST_CHECK(table.evaluate(location, vertexFlash, negativeFlash, useful, lnK, &starts)
                    == Table::Phase::Liquid);
        table.note(Table::Outcome::Flash);
        BOOST_CHECK_EQUAL(starts.clearlyStable, c.clear);
        BOOST_CHECK_EQUAL(starts.trial[0], !c.collapsed);
        BOOST_CHECK(!starts.trial[1]);
        if (!c.collapsed) {
            BOOST_CHECK_CLOSE(starts.lnK[0][2], -2.0, 1e-12);
        }
    }
}

BOOST_AUTO_TEST_SUITE_END()
