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
 * \brief The certified stability skip never certifies an unstable feed.
 *
 *        - With the skip off, inside a scope, the flash is the flash without
 *          the skip, bit for bit.
 *        - A feed walked in small steps from the single-phase region into the
 *          two-phase region (in pressure towards the bubble point, in
 *          composition towards the bubble point and towards the dew point):
 *          the skip certifies part of the single-phase steps, stops before the
 *          first unstable state, and every answer (phase state, label, phase
 *          compositions) is that of the flash without the skip.
 *        - In check mode the test runs at every step and contradicts no
 *          certificate.
 *        - A single phase whose feed the check evaluated leaves the check's
 *          parameter cache to its phase properties, which give from it the
 *          bits of a new cache.
 */
#include "config.h"

#define BOOST_TEST_MODULE PtFlashCertifiedSkip
#include <boost/test/unit_test.hpp>

#include <opm/material/constraintsolvers/PTFlash.hpp>
#include <opm/material/constraintsolvers/PTFlashCertificate.hpp>
#include <opm/material/constraintsolvers/PTFlashMethod.hpp>
#include <opm/material/fluidstates/CompositionalFluidState.hpp>
#include <opm/material/fluidsystems/GenericOilGasWaterFluidSystem.hpp>

#include <array>
#include <cmath>
#include <cstring>
#include <functional>

namespace {

using Scalar = double;
constexpr int numComponents = 3;
using FluidSystem = Opm::GenericOilGasWaterFluidSystem<Scalar, numComponents, false>;
using State = Opm::CompositionalFluidState<Scalar, FluidSystem>;
using Flash = Opm::PTFlash<Scalar, FluidSystem>;
using Certificate = Opm::PTFlashCertificate<Scalar, numComponents>;
using Scope = Opm::PTFlashCertificateScope<Scalar, numComponents>;
using Settings = Opm::PTFlashCertificateSettings;
using Counters = Opm::PTFlashCertificateCounters;
using Composition = std::array<Scalar, numComponents>;

constexpr auto oilPhaseIdx = FluidSystem::oilPhaseIdx;
constexpr auto gasPhaseIdx = FluidSystem::gasPhaseIdx;
constexpr Scalar temperature = 423.15;
constexpr Scalar tolerance = 1e-8;

void initFluid()
{
    static bool initialized = false;
    if (initialized) {
        return;
    }
    initialized = true;
    FluidSystem::init();
    using CP = FluidSystem::ComponentParam;
    FluidSystem::addComponent(CP{"CO2", 44.00e-3, 304.128, 73.773e5, 0.09412, 0.22394});
    FluidSystem::addComponent(CP{"METHANE", 16.04e-3, 190.564, 45.992e5, 0.09863, 0.01142});
    FluidSystem::addComponent(CP{"DECANE", 142.28e-3, 617.7, 21.03e5, 0.60980, 0.4884});
    FluidSystem::setInteractionCoefficients({0.10, 0.10, 0.04});
    FluidSystem::setEosType(Opm::CompositionalConfig::EOSType::PR);
}

// A cold start as a simulator gives it: Wilson's ratios, no phase state.
State coldState(const Scalar p, const Composition& z)
{
    State state;
    state.setPressure(oilPhaseIdx, p);
    state.setPressure(gasPhaseIdx, p);
    state.setTemperature(temperature);
    for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
        state.setMoleFraction(compIdx, z[compIdx]);
    }
    for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
        state.setKvalue(compIdx, state.wilsonK_(compIdx, 0));
    }
    state.setLvalue(-1.0);
    return state;
}

struct Answer
{
    bool single_phase;
    State state;
};

Answer flash(const Scalar p, const Composition& z)
{
    State state = coldState(p, z);
    const bool single_phase
        = Flash::flash_solve_scalar(state, Opm::PTFlashMethod::SsiNewton, tolerance, 0);
    return {single_phase, state};
}

bool sameAnswer(const Answer& a, const Answer& b)
{
    if (a.single_phase != b.single_phase || a.state.L() != b.state.L()) {
        return false;
    }
    for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
        if (a.state.moleFraction(oilPhaseIdx, compIdx) != b.state.moleFraction(oilPhaseIdx, compIdx)
            || a.state.moleFraction(gasPhaseIdx, compIdx)
                != b.state.moleFraction(gasPhaseIdx, compIdx)) {
            return false;
        }
    }
    return true;
}

struct Walk
{
    long steps = 0;
    long skipped = 0;
    long firstUnstable = -1;
    long lastSkipped = -1;
    long falseCertificates = 0;
    long mismatches = 0;
};

// Every step flashed without a scope (the reference) and inside the scope of
// one cell, in the given mode; the answers compared step by step.
Walk walk(const long steps,
          const std::function<std::pair<Scalar, Composition>(long)>& feed,
          const Settings::Mode mode)
{
    Walk result;
    Certificate certificate;
    for (long step = 0; step < steps; ++step) {
        // a few steps into the two-phase region are enough
        if (result.firstUnstable >= 0 && step > result.firstUnstable + 50) {
            break;
        }
        const auto [p, z] = feed(step);
        Settings::set(Settings::Mode::Off);
        const Answer reference = flash(p, z);
        Settings::set(mode);
        const long skipped_before = Counters::get().skipped;
        const long false_before = Counters::get().falseCertificates;
        Answer answer;
        {
            const Scope scope(certificate, 7);
            answer = flash(p, z);
        }
        Settings::set(Settings::Mode::Off);
        const bool skipped = Counters::get().skipped > skipped_before;
        result.falseCertificates += Counters::get().falseCertificates - false_before;
        ++result.steps;
        if (skipped) {
            ++result.skipped;
            result.lastSkipped = step;
        }
        if (!reference.single_phase && result.firstUnstable < 0) {
            result.firstUnstable = step;
        }
        if (!sameAnswer(reference, answer)) {
            ++result.mismatches;
        }
    }
    return result;
}

void checkWalk(const Walk& w)
{
    BOOST_CHECK_EQUAL(w.mismatches, 0);
    BOOST_CHECK_EQUAL(w.falseCertificates, 0);
    // the walk reaches the two-phase region
    BOOST_CHECK(w.firstUnstable > 0);
    // the skip acts on the way and stops before the first unstable state
    BOOST_CHECK(w.skipped > 0);
    BOOST_CHECK(w.lastSkipped < w.firstUnstable);
}

// towards the bubble point in pressure: the deck fluid of the undersaturated
// case, whose vapour-like trial ends at a stationary point below 160 bar
std::pair<Scalar, Composition> pressureWalk(const long step)
{
    return {150e5 - step * 0.05e5, Composition{0.1, 0.3, 0.6}};
}

// towards the bubble point in composition: methane replaces decane at 150 bar
std::pair<Scalar, Composition> bubbleWalk(const long step)
{
    const Scalar methane = 0.3 + step * 2e-4;
    return {150e5, Composition{0.1, methane, 0.9 - methane}};
}

// towards the dew point in composition: decane enters a lean gas at 150 bar
std::pair<Scalar, Composition> dewWalk(const long step)
{
    const Scalar decane = 0.01 + step * 1e-4;
    return {150e5, Composition{0.1, 0.9 - decane, decane}};
}

} // namespace

BOOST_AUTO_TEST_CASE(OffIsTheFlashWithoutTheSkip)
{
    initFluid();
    Settings::set(Settings::Mode::Off);
    Certificate certificate;
    for (const Scalar p : {120e5, 130e5, 150e5, 200e5}) {
        const Composition z{0.1, 0.3, 0.6};
        const Answer reference = flash(p, z);
        Answer answer;
        {
            const Scope scope(certificate, 0);
            answer = flash(p, z);
        }
        BOOST_CHECK(sameAnswer(reference, answer));
        BOOST_CHECK(!certificate.valid);
    }
}

BOOST_AUTO_TEST_CASE(CertifiedPressureWalk)
{
    initFluid();
    const Walk w = walk(1200, pressureWalk, Settings::Mode::Certified);
    BOOST_TEST_MESSAGE("pressure walk: " << w.steps << " steps, " << w.skipped << " skipped, last "
                       << w.lastSkipped << ", first unstable " << w.firstUnstable);
    checkWalk(w);
}

BOOST_AUTO_TEST_CASE(CertifiedBubbleWalk)
{
    initFluid();
    const Walk w = walk(2000, bubbleWalk, Settings::Mode::Certified);
    BOOST_TEST_MESSAGE("bubble walk: " << w.steps << " steps, " << w.skipped << " skipped, last "
                       << w.lastSkipped << ", first unstable " << w.firstUnstable);
    checkWalk(w);
}

BOOST_AUTO_TEST_CASE(CertifiedDewWalk)
{
    initFluid();
    const Walk w = walk(2000, dewWalk, Settings::Mode::Certified);
    BOOST_TEST_MESSAGE("dew walk: " << w.steps << " steps, " << w.skipped << " skipped, last "
                       << w.lastSkipped << ", first unstable " << w.firstUnstable);
    checkWalk(w);
}

// The phase properties of a single phase evaluate the feed on the oil and the
// gas root at the phase pressures, as the certificate check did: after a
// skipped test the flash keeps the check's cache, and the properties and their
// slopes from it are those from a new cache, bit for bit.
BOOST_AUTO_TEST_CASE(SkippedTestLeavesTheCheckCache)
{
    initFluid();
    using ParamCache = FluidSystem::ParameterCache<Scalar>;
    const auto sameBits = [](const auto& a, const auto& b) {
        return std::memcmp(&a, &b, sizeof(a)) == 0;
    };
    Settings::set(Settings::Mode::Certified);
    Certificate certificate;
    long skipped = 0;
    long compared = 0;
    for (long step = 0; step < 400; ++step) {
        const auto [p, z] = pressureWalk(step);
        const long skipped_before = Counters::get().skipped;
        Answer answer;
        {
            const Scope scope(certificate, 3);
            answer = flash(p, z);
        }
        const ParamCache* kept = Flash::lastTwoPhaseCache(answer.state, 0);
        if (Counters::get().skipped == skipped_before) {
            continue;
        }
        ++skipped;
        BOOST_REQUIRE(answer.single_phase);
        BOOST_REQUIRE(kept != nullptr);
        ParamCache fresh(0);
        for (const unsigned phaseIdx : {static_cast<unsigned>(oilPhaseIdx),
                                        static_cast<unsigned>(gasPhaseIdx)}) {
            fresh.updatePhase(answer.state, phaseIdx);
            FluidSystem::PhasePropertyValues kept_values, fresh_values;
            FluidSystem::PhasePropertySlopes kept_slopes, fresh_slopes;
            BOOST_REQUIRE(FluidSystem::phasePropertyDerivatives(answer.state, *kept, phaseIdx,
                                                                kept_values, kept_slopes));
            BOOST_REQUIRE(FluidSystem::phasePropertyDerivatives(answer.state, fresh, phaseIdx,
                                                                fresh_values, fresh_slopes));
            BOOST_CHECK(sameBits(kept_values, fresh_values));
            BOOST_CHECK(sameBits(kept_slopes, fresh_slopes));
            BOOST_CHECK(sameBits(kept->molarVolume(phaseIdx), fresh.molarVolume(phaseIdx)));
            ++compared;
        }
        // one bit away from the feed, the state has no kept cache
        State moved = answer.state;
        moved.setPressure(oilPhaseIdx, std::nextafter(p, 2 * p));
        BOOST_CHECK(Flash::lastTwoPhaseCache(moved, 0) == nullptr);
    }
    Settings::set(Settings::Mode::Off);
    BOOST_TEST_MESSAGE("skipped tests " << skipped << ", phases compared " << compared);
    BOOST_CHECK(skipped > 0);
}

BOOST_AUTO_TEST_CASE(CheckModeFindsNoFalseCertificate)
{
    initFluid();
    for (const auto& feed : {std::function(pressureWalk), std::function(bubbleWalk),
                             std::function(dewWalk)}) {
        const Walk w = walk(2000, feed, Settings::Mode::Check);
        checkWalk(w);
    }
}
