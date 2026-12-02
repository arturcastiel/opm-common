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
 * \brief The remote certificate of the certified stability skip (both trials
 *        collapsed) never certifies an unstable feed.
 *
 *        - With the remote certificate switched on but the skip off, inside a
 *          scope, the flash is the flash without the skip, bit for bit.
 *        - A feed walked from the remote region (both trials collapse) through
 *          the shadow region into the two-phase region, in pressure and in
 *          composition, in small and in large steps: the remote certificate
 *          skips tests in the remote region, every skip stops before the first
 *          unstable state, and every answer (phase state, label, phase
 *          compositions) is that of the flash without the skip.
 *        - In check mode the test runs at every step and contradicts no
 *          certificate of either kind.
 */
#include "config.h"

#define BOOST_TEST_MODULE PtFlashRemoteCertificate
#include <boost/test/unit_test.hpp>

#include <opm/material/constraintsolvers/PTFlash.hpp>
#include <opm/material/constraintsolvers/PTFlashCertificate.hpp>
#include <opm/material/constraintsolvers/PTFlashMethod.hpp>
#include <opm/material/fluidstates/CompositionalFluidState.hpp>
#include <opm/material/fluidsystems/GenericOilGasWaterFluidSystem.hpp>

#include <array>
#include <cmath>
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
    long remoteSkipped = 0;
    long shadowSkipped = 0;
    long firstUnstable = -1;
    long lastSkipped = -1;
    long falseCertificates = 0;
    long mismatches = 0;
};

// Every step flashed without a scope (the reference) and inside the scope of
// one cell with both certificates, in the given mode; the answers compared
// step by step.
Walk walk(const long steps,
          const std::function<std::pair<Scalar, Composition>(long)>& feed,
          const Settings::Mode mode)
{
    Walk result;
    Certificate certificate;
    auto& counters = Counters::get();
    for (long step = 0; step < steps; ++step) {
        // a few steps into the two-phase region are enough
        if (result.firstUnstable >= 0 && step > result.firstUnstable + 50) {
            break;
        }
        const auto [p, z] = feed(step);
        Settings::set(Settings::Mode::Off);
        Settings::setRemote(false);
        const Answer reference = flash(p, z);
        Settings::set(mode);
        Settings::setRemote(true);
        const long remote_before = counters.remoteSkipped;
        const long shadow_before = counters.skipped;
        const long false_before = counters.falseCertificates + counters.remoteFalseCertificates;
        Answer answer;
        {
            const Scope scope(certificate, 3);
            answer = flash(p, z);
        }
        Settings::set(Settings::Mode::Off);
        Settings::setRemote(false);
        const long remote = counters.remoteSkipped - remote_before;
        const long shadow = counters.skipped - shadow_before;
        result.falseCertificates
            += counters.falseCertificates + counters.remoteFalseCertificates - false_before;
        ++result.steps;
        result.remoteSkipped += remote;
        result.shadowSkipped += shadow;
        if (remote + shadow > 0) {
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

void checkWalk(const Walk& w, const char* name)
{
    BOOST_TEST_MESSAGE(name << ": " << w.steps << " steps, " << w.remoteSkipped
                            << " skipped by the remote certificate, " << w.shadowSkipped
                            << " by the shadow one, last skipped " << w.lastSkipped
                            << ", first unstable " << w.firstUnstable);
    BOOST_CHECK_EQUAL(w.mismatches, 0);
    BOOST_CHECK_EQUAL(w.falseCertificates, 0);
    // the walk reaches the two-phase region
    BOOST_CHECK(w.firstUnstable > 0);
    // the remote certificate acts on the way, and no skip reaches the first
    // unstable state
    BOOST_CHECK(w.remoteSkipped > 0);
    BOOST_CHECK(w.lastSkipped < w.firstUnstable);
}

// in pressure, from far above the stability test limit (about 160 bar) to
// the bubble point, by 0.05 bar
std::pair<Scalar, Composition> pressureWalk(const long step)
{
    return {300e5 - step * 0.05e5, Composition{0.1, 0.3, 0.6}};
}

// the same by 1 bar: each move is twenty times larger
std::pair<Scalar, Composition> coarsePressureWalk(const long step)
{
    return {300e5 - step * 1e5, Composition{0.1, 0.3, 0.6}};
}

// in composition at 300 bar: methane replaces decane up to the bubble point
std::pair<Scalar, Composition> bubbleWalk(const long step)
{
    const Scalar methane = 0.3 + step * 2e-4;
    return {300e5, Composition{0.1, methane, 0.9 - methane}};
}

// in composition at 300 bar: decane, a trace, grows by 0.1 % a step in a lean
// gas up to the dew point (the transfer bound moves with ln z_i, so a trace
// is certified only for small relative moves)
std::pair<Scalar, Composition> dewWalk(const long step)
{
    const Scalar decane = 0.002 * std::pow(1.001, static_cast<Scalar>(step));
    return {300e5, Composition{0.1, 0.9 - decane, decane}};
}

} // namespace

BOOST_AUTO_TEST_CASE(SkipOffIsTheFlashWithoutTheSkip)
{
    initFluid();
    Settings::set(Settings::Mode::Off);
    Settings::setRemote(true);
    Certificate certificate;
    for (const Scalar p : {120e5, 150e5, 200e5, 300e5, 300e5, 299e5}) {
        const Composition z{0.1, 0.3, 0.6};
        Settings::setRemote(false);
        const Answer reference = flash(p, z);
        Settings::setRemote(true);
        Answer answer;
        {
            const Scope scope(certificate, 0);
            answer = flash(p, z);
        }
        BOOST_CHECK(sameAnswer(reference, answer));
        BOOST_CHECK(!certificate.valid);
        BOOST_CHECK(!certificate.remote);
    }
    Settings::setRemote(false);
}

BOOST_AUTO_TEST_CASE(RemotePressureWalk)
{
    initFluid();
    checkWalk(walk(4000, pressureWalk, Settings::Mode::Certified), "pressure walk");
}

BOOST_AUTO_TEST_CASE(RemoteCoarsePressureWalk)
{
    initFluid();
    checkWalk(walk(300, coarsePressureWalk, Settings::Mode::Certified), "coarse pressure walk");
}

BOOST_AUTO_TEST_CASE(RemoteBubbleWalk)
{
    initFluid();
    checkWalk(walk(4000, bubbleWalk, Settings::Mode::Certified), "bubble walk");
}

BOOST_AUTO_TEST_CASE(RemoteDewWalk)
{
    initFluid();
    checkWalk(walk(5000, dewWalk, Settings::Mode::Certified), "dew walk");
}

BOOST_AUTO_TEST_CASE(CheckModeFindsNoFalseCertificate)
{
    initFluid();
    for (const auto& feed : {std::function(pressureWalk), std::function(coarsePressureWalk),
                             std::function(bubbleWalk), std::function(dewWalk)}) {
        checkWalk(walk(5000, feed, Settings::Mode::Check), "check mode");
    }
}
