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
 * \brief A stability trial stops at a point that proves the instability.
 *
 * Below its bubble point the oil of the compositional decks (CO2, C1, C10 at
 * 0.1, 0.3, 0.6; no interaction coefficients) at 423.15 K splits. Its
 * vapour-like trial phase falls well below the tangent plane of the feed on
 * its way to its stationary point; it stops there, and the split is the one
 * the converged trial starts. A trial next to the feed (the SPE5 oil at
 * 173 bar and 258 K, a single liquid) and a trial that ends barely below the
 * plane next to a critical point (a cell of the NEARMMP deck) do not stop
 * early: the first collapses onto the feed, the second is converged, and
 * their answers are those of the converged trials.
 */
#include "config.h"

#define OPM_FLASH_STATISTICS 1

#define BOOST_TEST_MODULE PtFlashEarlyInstability
#include <boost/test/unit_test.hpp>

#include <opm/material/constraintsolvers/FlashStatistics.hpp>
#include <opm/material/constraintsolvers/PTFlash.hpp>
#include <opm/material/constraintsolvers/PTFlashMethod.hpp>
#include <opm/material/fluidstates/CompositionalFluidState.hpp>
#include <opm/material/fluidsystems/GenericOilGasWaterFluidSystem.hpp>

#include <array>

using Scalar = double;
template <int n>
using FluidSystem = Opm::GenericOilGasWaterFluidSystem<Scalar, n, false>;
template <int n>
using FluidState = Opm::CompositionalFluidState<Scalar, FluidSystem<n>>;
template <int n>
using PtFlash = Opm::PTFlash<Scalar, FluidSystem<n>>;

namespace {

struct Fixture
{
    Fixture()
    {
        using CP3 = FluidSystem<3>::ComponentParam;
        FluidSystem<3>::init();
        FluidSystem<3>::addComponent(CP3{"CO2", 44.00e-3, 304.128, 73.773e5, 0.09412, 0.22394});
        FluidSystem<3>::addComponent(CP3{"METHANE", 16.04e-3, 190.564, 45.992e5, 0.09863, 0.01142});
        FluidSystem<3>::addComponent(CP3{"DECANE", 142.28e-3, 617.7, 21.03e5, 0.60980, 0.4884});
        FluidSystem<3>::setInteractionCoefficients({0.0, 0.0, 0.0});
        using CP6 = FluidSystem<6>::ComponentParam;
        FluidSystem<6>::init();
        FluidSystem<6>::addComponent(CP6{"C1", 16.04e-3, 190.56, 46.043e5, 0.0998, 0.013});
        FluidSystem<6>::addComponent(CP6{"C3", 44.10e-3, 369.83, 42.493e5, 0.2005, 0.1524});
        FluidSystem<6>::addComponent(CP6{"C6", 86.18e-3, 507.44, 30.123e5, 0.3698, 0.3007});
        FluidSystem<6>::addComponent(CP6{"C10", 142.29e-3, 617.67, 20.960e5, 0.6297, 0.4885});
        FluidSystem<6>::addComponent(CP6{"C15", 206.00e-3, 705.56, 13.790e5, 1.0423, 0.6500});
        FluidSystem<6>::addComponent(CP6{"C20", 282.00e-3, 766.67, 11.170e5, 1.3412, 0.8500});
        FluidSystem<6>::setInteractionCoefficients(
            {0, 0, 0, 0, 0, 0, 0.05, 0.005, 0, 0, 0.05, 0.005, 0, 0, 0});
    }
};

struct Flashed
{
    bool single;
    Scalar L;
    long early_exits;
};

// The scalar flash of a state; Wilson's ratios unless ratios are given.
template <int n>
Flashed flash(const Scalar pressure, const Scalar temperature, const std::array<Scalar, n>& z,
              const std::array<Scalar, n>* K, const Scalar L)
{
    FluidState<n> fs;
    for (unsigned phaseIdx = 0; phaseIdx < FluidSystem<n>::numPhases; ++phaseIdx) {
        fs.setPressure(phaseIdx, pressure);
    }
    fs.setTemperature(temperature);
    for (int compIdx = 0; compIdx < n; ++compIdx) {
        fs.setMoleFraction(compIdx, z[compIdx]);
    }
    for (int compIdx = 0; compIdx < n; ++compIdx) {
        fs.setKvalue(compIdx, K != nullptr ? (*K)[compIdx] : fs.wilsonK_(compIdx, 0));
    }
    fs.setLvalue(L);
    auto& statistics = Opm::FlashStatistics::get();
    statistics.reset();
    const bool single = PtFlash<n>::flash_solve_scalar(fs, Opm::PTFlashMethod::SsiNewton, 1e-8,
                                                       /*eosRegionIdx=*/0, 0);
    return {single, fs.L(), statistics.stabilityEarlyExits};
}

} // namespace

BOOST_GLOBAL_FIXTURE(Fixture);

BOOST_AUTO_TEST_CASE(TrialStopsBelowThePlaneWithTheSameSplit)
{
    // pressure [Pa], the liquid fraction of the converged trials (to 1e-7).
    const std::array<std::array<Scalar, 2>, 3> states{{{40e5, 0.71377830029474199}, {60e5, 0.78631900609448813}, {80e5, 0.86551224816865768}}};
    for (const auto& [pressure, liquid_fraction] : states) {
        BOOST_TEST_CONTEXT("p " << pressure << " Pa")
        {
            const Flashed flashed = flash<3>(pressure, 423.15, {0.1, 0.3, 0.6}, nullptr, -1.0);
            BOOST_CHECK(!flashed.single);
            BOOST_CHECK_GE(flashed.early_exits, 1);
            BOOST_CHECK_SMALL(flashed.L - liquid_fraction, 1e-7);
        }
    }
}

BOOST_AUTO_TEST_CASE(TrialNextToTheFeedDecidesNothing)
{
    // Its vapour-like trial passes below the plane within a few per cent of
    // the feed and collapses onto it: a single liquid.
    const Flashed flashed
        = flash<6>(173e5, 258.0, {0.5, 0.03, 0.07, 0.2, 0.15, 0.05}, nullptr, -1.0);
    BOOST_CHECK(flashed.single);
    BOOST_CHECK_EQUAL(flashed.L, 1.0);
    BOOST_CHECK_EQUAL(flashed.early_exits, 0);
}

BOOST_AUTO_TEST_CASE(NearCriticalTrialIsConverged)
{
    // A cell of the NEARMMP deck that comes in single-phase: its trial ends
    // barely below the plane, and the split from the converged trial stops
    // at the flash tolerance on this nearly coincident pair.
    FluidSystem<3>::setInteractionCoefficients({0.10, 0.10, 0.04});
    const std::array<Scalar, 3> incoming_K{1.0649923815754219, 3.5188641685842543,
                                           0.00024012471701983433};
    const Flashed flashed
        = flash<3>(14626747.117064571, 343.15,
                   {0.8428036276818265, 0.06444247558751044, 0.09275389673066307}, &incoming_K,
                   1.0);
    FluidSystem<3>::setInteractionCoefficients({0.0, 0.0, 0.0});
    BOOST_CHECK(!flashed.single);
    BOOST_CHECK_EQUAL(flashed.early_exits, 0);
    BOOST_CHECK_SMALL(flashed.L - 0.32704087920335406, 1e-9);
}
