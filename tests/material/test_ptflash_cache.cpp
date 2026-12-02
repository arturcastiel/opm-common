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
 * \brief The flash cache only feeds the flash: inside a scope it may start the
 *        split and give the derivatives, never a value.
 *
 *        - Without a scope the flash is the flash without the cache, bit for bit.
 *        - The chord reuses a cell's derivatives at the state of its last
 *          derivative pass, and runs the pass again once the state moved by
 *          more than delta; that pass is the one without the cache.
 *        - The slopes of the table approach the derivatives as the boxes
 *          shrink.
 *        - A split started from the table ends at the answer of the cold
 *          flash.
 */
#include "config.h"

#define BOOST_TEST_MODULE PtFlashCache
#include <boost/test/unit_test.hpp>

#include <opm/material/constraintsolvers/PTFlash.hpp>
#include <opm/material/constraintsolvers/PTFlashCache.hpp>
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
using Evaluation = Opm::DenseAd::Evaluation<Scalar, numComponents>;
using FluidState = Opm::CompositionalFluidState<Evaluation, FluidSystem>;
using Flash = Opm::PTFlash<Scalar, FluidSystem>;
using Cache = Opm::PTFlashCache<Scalar, FluidSystem>;
using Scope = Opm::PTFlashCacheScope<Scalar, numComponents>;
using Cell = Opm::PTFlashCacheCell<Scalar, numComponents>;
using Settings = Opm::PTFlashCacheSettings;

constexpr auto oilPhaseIdx = FluidSystem::oilPhaseIdx;
constexpr auto gasPhaseIdx = FluidSystem::gasPhaseIdx;
constexpr Scalar temperature = 423.15;

void initFluid()
{
    FluidSystem::init();
    using CP = FluidSystem::ComponentParam;
    FluidSystem::addComponent(CP{"CO2", 44.00e-3, 304.128, 73.773e5, 0.09412, 0.22394});
    FluidSystem::addComponent(CP{"METHANE", 16.04e-3, 190.564, 45.992e5, 0.09863, 0.01142});
    FluidSystem::addComponent(CP{"DECANE", 142.28e-3, 617.7, 21.03e5, 0.60980, 0.4884});
    FluidSystem::setInteractionCoefficients({0.0, 0.0, 0.0});
    FluidSystem::setEosType(Opm::CompositionalConfig::EOSType::PR);
}

// A cold state with derivatives in p and the first two mole fractions, as the
// simulator's primary variables give them.
FluidState state(const Scalar p, const Scalar z0, const Scalar z1)
{
    FluidState fs;
    const Evaluation zc0 = Evaluation::createVariable(z0, 1);
    const Evaluation zc1 = Evaluation::createVariable(z1, 2);
    fs.setMoleFraction(0, zc0);
    fs.setMoleFraction(1, zc1);
    fs.setMoleFraction(2, 1.0 - zc0 - zc1);
    const Evaluation pe = Evaluation::createVariable(p, 0);
    fs.setPressure(oilPhaseIdx, pe);
    fs.setPressure(gasPhaseIdx, pe);
    fs.setTemperature(temperature);
    for (int i = 0; i < numComponents; ++i) {
        fs.setKvalue(i, fs.wilsonK_(i, 0));
    }
    fs.setLvalue(-1.0);
    return fs;
}

bool solve(FluidState& fs)
{
    return Flash::solve(fs, Opm::PTFlashMethod::SsiNewton, 1e-8, 0, 0);
}

// The largest difference of the answers, values and derivatives, relative to
// the size of each.
Scalar difference(const FluidState& a, const FluidState& b, const bool derivatives)
{
    Scalar d = 0;
    const auto one = [&](const Evaluation& u, const Evaluation& v) {
        d = std::max(d, std::abs(u.value() - v.value()));
        if (derivatives) {
            for (int m = 0; m < Evaluation::numVars; ++m) {
                d = std::max(d, std::abs(u.derivative(m) - v.derivative(m))
                                    / std::max(Scalar{1e-12}, std::abs(v.derivative(m))));
            }
        }
    };
    for (int i = 0; i < numComponents; ++i) {
        one(a.moleFraction(oilPhaseIdx, i), b.moleFraction(oilPhaseIdx, i));
        one(a.moleFraction(gasPhaseIdx, i), b.moleFraction(gasPhaseIdx, i));
    }
    one(a.L(), b.L());
    return d;
}

struct Fixture
{
    Fixture()
    {
        initFluid();
    }
    ~Fixture()
    {
        Settings::set(Settings{});
    }
};

// a two-phase state of this fluid (C1-rich gas over a decane liquid)
constexpr Scalar p0 = 60e5;
constexpr Scalar za = 0.10;
constexpr Scalar zb = 0.55;

} // namespace

BOOST_FIXTURE_TEST_CASE(WithoutAScopeTheFlashIsUnchanged, Fixture)
{
    FluidState plain = state(p0, za, zb);
    BOOST_REQUIRE(!solve(plain));
    Settings chord;
    chord.derivatives = Settings::Derivatives::Chord;
    Settings::set(chord);
    FluidState cached = state(p0, za, zb);
    solve(cached);
    BOOST_CHECK_EQUAL(difference(cached, plain, true), 0.0);
}

BOOST_FIXTURE_TEST_CASE(ChordReusesTheDerivativesUntilTheStateMoves, Fixture)
{
    Settings chord;
    chord.derivatives = Settings::Derivatives::Chord;
    chord.delta = 1e-3;
    Settings::set(chord);
    Cell cell;
    const auto& stats = Cache::get().statistics();
    const long used = stats.chordUsed;
    const long moved = stats.chordMoved;

    FluidState first = state(p0, za, zb);
    {
        const Scope scope(cell, 0, false);
        BOOST_REQUIRE(!solve(first));
    }
    BOOST_CHECK(cell.hasAnchor);

    // a small move: the values are the flash's, the derivatives the anchor's
    FluidState near = state(p0 * (1 + 2e-4), za + 2e-4, zb - 1e-4);
    FluidState nearPlain = state(p0 * (1 + 2e-4), za + 2e-4, zb - 1e-4);
    solve(nearPlain);
    {
        const Scope scope(cell, 0, false);
        solve(near);
    }
    BOOST_CHECK_EQUAL(stats.chordUsed, used + 1);
    BOOST_CHECK_EQUAL(difference(near, nearPlain, false), 0.0);
    for (int m = 0; m < Evaluation::numVars; ++m) {
        BOOST_CHECK_CLOSE(near.L().derivative(m), first.L().derivative(m), 1e-9);
        for (int i = 0; i < numComponents; ++i) {
            BOOST_CHECK_CLOSE(near.moleFraction(oilPhaseIdx, i).derivative(m),
                              first.moleFraction(oilPhaseIdx, i).derivative(m), 1e-9);
            BOOST_CHECK_CLOSE(near.moleFraction(gasPhaseIdx, i).derivative(m),
                              first.moleFraction(gasPhaseIdx, i).derivative(m), 1e-9);
        }
    }

    // a move beyond delta: the derivative pass, as without the cache
    FluidState far = state(p0 * 1.01, za + 2e-3, zb);
    FluidState farPlain = state(p0 * 1.01, za + 2e-3, zb);
    solve(farPlain);
    {
        const Scope scope(cell, 0, false);
        solve(far);
    }
    BOOST_CHECK_EQUAL(stats.chordMoved, moved + 1);
    BOOST_CHECK_EQUAL(difference(far, farPlain, true), 0.0);
}

BOOST_FIXTURE_TEST_CASE(TableSlopesApproachTheDerivatives, Fixture)
{
    FluidState exact = state(p0 + 3.3e4, za + 0.0031, zb + 0.0017);
    BOOST_REQUIRE(!solve(exact));
    Cache::Sensitivity Je;
    BOOST_REQUIRE(Cache::sensitivityOf_(exact, Je));
    const Cache::StateVector s{p0 + 3.3e4, za + 0.0031, zb + 0.0017};
    Scalar last = 1e300;
    for (const int n : {16, 64, 256}) {
        Settings table;
        table.derivatives = Settings::Derivatives::Table;
        table.intervals = n;
        Settings::set(table);
        Cache cache;
        Opm::CompositionalFluidState<Scalar, FluidSystem> scalar;
        scalar.setTemperature(temperature);
        Cache::Sensitivity J;
        BOOST_REQUIRE(cache.tableSlopes_<Flash>(scalar, s, J, Opm::PTFlashMethod::SsiNewton, 1e-8, 0));
        Scalar num = 0, den = 0;
        for (int j = 0; j < Cache::numAnswers; ++j) {
            for (int a = 0; a < Cache::numStates; ++a) {
                const Scalar scale = a == 0 ? s[0] : 1.0;
                num += std::pow((J[j * 3 + a] - Je[j * 3 + a]) * scale, 2);
                den += std::pow(Je[j * 3 + a] * scale, 2);
            }
        }
        const Scalar error = std::sqrt(num / den);
        BOOST_TEST_MESSAGE("table slopes, " << n << " intervals: relative error " << error);
        BOOST_CHECK_LT(error, last);
        last = error;
    }
    BOOST_CHECK_LT(last, 0.05);
}

BOOST_FIXTURE_TEST_CASE(ASplitStartedFromTheTableEndsAtTheColdAnswer, Fixture)
{
    FluidState cold = state(p0, za, zb);
    BOOST_REQUIRE(!solve(cold));
    Settings seed;
    seed.seed = Settings::Seed::Table;
    seed.intervals = 32;
    Settings::set(seed);
    const auto& stats = Cache::get().statistics();
    const long kept = stats.seedKept;
    Cell cell;
    FluidState seeded = state(p0, za, zb);
    {
        const Scope scope(cell, 0, false);
        BOOST_REQUIRE(!solve(seeded));
    }
    BOOST_CHECK_EQUAL(stats.seedKept, kept + 1);
    BOOST_CHECK_LT(difference(seeded, cold, false), 1e-7);
}
