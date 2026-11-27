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
 * \brief The optional, approximate speed-ups of PTFlash (PTFlashApproximations):
 *        the stability bypass, the on-demand phase map (OBL) and in-situ
 *        adaptive tabulation (ISAT). Each is switched on here through the
 *        settings, and each must answer where it should, keep out where it
 *        should not, and stay close to the flash without it.
 */
#include "config.h"

#define OPM_FLASH_STATISTICS 1

#define BOOST_TEST_MODULE PtFlashApproximations
#include <boost/test/unit_test.hpp>

#include <opm/material/constraintsolvers/FlashStatistics.hpp>
#include <opm/material/constraintsolvers/PTFlash.hpp>
#include <opm/material/constraintsolvers/PTFlashApproximations.hpp>
#include <opm/material/constraintsolvers/PTFlashMethod.hpp>
#include <opm/material/densead/Evaluation.hpp>
#include <opm/material/fluidstates/CompositionalFluidState.hpp>
#include <opm/material/fluidsystems/GenericOilGasWaterFluidSystem.hpp>

#include <array>
#include <cmath>

namespace {

using Scalar = double;
constexpr int numComponents = 3;
using FluidSystem = Opm::GenericOilGasWaterFluidSystem<Scalar, numComponents, false>;
// Pressure and the first two overall mole fractions, as in the simulator.
using Evaluation = Opm::DenseAd::Evaluation<Scalar, numComponents>;
using FluidState = Opm::CompositionalFluidState<Evaluation, FluidSystem>;
using Flash = Opm::PTFlash<Scalar, FluidSystem>;
using Composition = std::array<Scalar, numComponents>;
using Settings = Opm::PTFlashApproximations;

constexpr auto oilPhaseIdx = FluidSystem::oilPhaseIdx;
constexpr auto gasPhaseIdx = FluidSystem::gasPhaseIdx;
constexpr Scalar flashTolerance = 1e-8;

// CO2, methane and decane with the data of the simple compositional decks;
// every option off before and after each test.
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
    }

    ~Fixture()
    {
        Settings::get() = Settings{};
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

// The next state of the same cell: its own composition, pressure and
// temperature, seeded with the K and L the cell's last flash left.
FluidState nextState(const FluidState& previous, const Scalar pressure, const Scalar temperature,
                     const Composition& z)
{
    FluidState fs = makeState(pressure, temperature, z);
    for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
        fs.setKvalue(compIdx, Opm::getValue(previous.K(compIdx)));
    }
    fs.setLvalue(Opm::getValue(previous.L()));
    return fs;
}

bool solve(FluidState& fs)
{
    return Flash::solve(fs, Opm::PTFlashMethod::SsiNewton, flashTolerance, /*eosRegionIdx=*/0);
}

Composition moved(const Composition& z, const Scalar dz)
{
    Composition w = z;
    w[0] += dz;
    w[1] -= dz;
    return w;
}

} // namespace

BOOST_FIXTURE_TEST_SUITE(PtFlashApproximations, Fixture)

// A decisively stable vapour is remembered by its incoming ratios; the next
// flash of the cell a small step away is single-phase without a test, one far
// away is tested again.
BOOST_AUTO_TEST_CASE(BypassOnlyInsideTheWindowOfItsReference)
{
    Settings::get().stabilityBypass = true;
    auto& statistics = Opm::FlashStatistics::get();
    const Composition z{0.05, 0.94, 0.01};
    const Scalar p = 20e5;
    const Scalar T = 450.0;

    FluidState first = makeState(p, T, z);
    statistics.reset();
    BOOST_REQUIRE(solve(first));
    BOOST_CHECK_EQUAL(statistics.stabilityTests, 1);

    // One Newton iteration of the simulator: +0.1 % p, +0.05 K, +5e-4 in z.
    FluidState near = nextState(first, 1.001 * p, T + 0.05, moved(z, 5e-4));
    statistics.reset();
    BOOST_CHECK(solve(near));
    BOOST_CHECK_EQUAL(statistics.stabilityTests, 0);
    BOOST_CHECK_EQUAL(statistics.cacheHits, 1);
    BOOST_CHECK_EQUAL(Opm::getValue(near.L()), Opm::getValue(first.L()));
    for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
        BOOST_CHECK_EQUAL(Opm::getValue(near.moleFraction(oilPhaseIdx, compIdx)),
                          Opm::getValue(near.moleFraction(compIdx)));
        BOOST_CHECK_EQUAL(Opm::getValue(near.moleFraction(gasPhaseIdx, compIdx)),
                          Opm::getValue(near.moleFraction(compIdx)));
    }

    // Three times the pressure is outside every window: tested.
    FluidState far = nextState(first, 3.0 * p, T, z);
    statistics.reset();
    solve(far);
    BOOST_CHECK_EQUAL(statistics.stabilityTests, 1);
    BOOST_CHECK_EQUAL(statistics.cacheHits, 0);

    // Off: the same small step is tested.
    Settings::get().stabilityBypass = false;
    FluidState off = nextState(first, 1.001 * p, T + 0.05, moved(z, 5e-4));
    statistics.reset();
    BOOST_CHECK(solve(off));
    BOOST_CHECK_EQUAL(statistics.stabilityTests, 1);
}

// The phase map gives the phase state of the flash without it on a grid
// across the two-phase boundary, two-phase answers to the flash tolerance,
// and answers from the map where its boxes allow it.
BOOST_AUTO_TEST_CASE(PhaseMapKeepsThePhaseStateOfTheFlash)
{
    auto& statistics = Opm::FlashStatistics::get();
    const Composition z{0.2, 0.4, 0.4};
    long fromMap = 0;
    int twoPhase = 0;
    int singlePhase = 0;
    for (int ip = 0; ip < 12; ++ip) {
        for (int it = 0; it < 12; ++it) {
            const Scalar p = (10.0 + 25.0 * ip) * 1e5;
            const Scalar T = 300.0 + 25.0 * it;
            Settings::get().table = Opm::PTFlashTableMode::Off;
            FluidState exact = makeState(p, T, z);
            const bool exactSingle = solve(exact);
            Settings::get().table = Opm::PTFlashTableMode::Skip;
            FluidState mapped = makeState(p, T, z);
            statistics.reset();
            const bool mappedSingle = solve(mapped);
            fromMap += statistics.cacheHits;
            BOOST_CHECK_EQUAL(mappedSingle, exactSingle);
            if (exactSingle) {
                ++singlePhase;
                BOOST_CHECK_EQUAL(Opm::getValue(mapped.L()), Opm::getValue(exact.L()));
                continue;
            }
            ++twoPhase;
            BOOST_CHECK_SMALL(Opm::getValue(mapped.L()) - Opm::getValue(exact.L()), 1e-6);
            for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
                for (const auto phaseIdx : {oilPhaseIdx, gasPhaseIdx}) {
                    BOOST_CHECK_SMALL(Opm::getValue(mapped.moleFraction(phaseIdx, compIdx))
                                          - Opm::getValue(exact.moleFraction(phaseIdx, compIdx)),
                                      1e-6);
                }
            }
        }
    }
    BOOST_CHECK_GT(twoPhase, 10);
    BOOST_CHECK_GT(singlePhase, 10);
    BOOST_CHECK_GT(fromMap, 50);
}

// A two-phase answer becomes a record; the next state of the cell inside its
// trust region is predicted without a flash, close to the flash's answer and
// with close derivatives; a state far away is flashed.
BOOST_AUTO_TEST_CASE(IsatPredictsInsideItsTrustRegion)
{
    auto& statistics = Opm::FlashStatistics::get();
    const Composition z{0.2, 0.4, 0.4};
    const Scalar p = 80e5;
    const Scalar T = 423.15;
    Settings::get().isatTolerance = 1e-6;

    FluidState first = makeState(p, T, z);
    BOOST_REQUIRE(!solve(first));

    const auto zNear = moved(z, 5e-4);
    FluidState predicted = nextState(first, 1.001 * p, T + 0.05, zNear);
    statistics.reset();
    BOOST_REQUIRE(!solve(predicted));
    BOOST_CHECK_EQUAL(statistics.cacheHits, 1);
    BOOST_CHECK_EQUAL(statistics.newtonIterations + statistics.ssiIterations, 0);
    BOOST_CHECK_EQUAL(statistics.eosUpdates, 0);

    Settings::get().isatTolerance = 0.0;
    FluidState exact = nextState(first, 1.001 * p, T + 0.05, zNear);
    BOOST_REQUIRE(!solve(exact));
    BOOST_CHECK_SMALL(Opm::getValue(predicted.L()) - Opm::getValue(exact.L()), 1e-5);
    for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
        for (const auto phaseIdx : {oilPhaseIdx, gasPhaseIdx}) {
            const auto& a = predicted.moleFraction(phaseIdx, compIdx);
            const auto& b = exact.moleFraction(phaseIdx, compIdx);
            BOOST_CHECK_SMALL(Opm::getValue(a) - Opm::getValue(b), 1e-5);
            for (int i = 0; i < Evaluation::numVars; ++i) {
                BOOST_CHECK_SMALL(a.derivative(i) - b.derivative(i),
                                  1e-2 * (std::abs(b.derivative(i)) + 1e-9));
            }
        }
    }

    // Ten per cent in pressure is outside the trust region: flashed.
    Settings::get().isatTolerance = 1e-6;
    FluidState far = nextState(first, 1.1 * p, T, z);
    statistics.reset();
    solve(far);
    BOOST_CHECK_EQUAL(statistics.cacheHits, 0);
}

BOOST_AUTO_TEST_SUITE_END()
