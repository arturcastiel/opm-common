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
 * \brief Stability trials across the slow-trial curve of a P-T map.
 *
 * The oil of the compositional decks (CO2, C1, C10 at 0.1, 0.3, 0.6; no
 * interaction coefficients) is single-phase above its two-phase region. The
 * states below lie on the curve where a stationary point of the vapour-like
 * trial's tangent-plane distance vanishes: the Hessian of the trial is close
 * to singular or indefinite, and the test from Wilson's ratios took 43-58
 * steps of both trials together, most of them substitution steps. Second-order
 * steps on a shifted Hessian, away from the feed, cross that region: the same
 * answer, single phase with the same label, in fewer than 30 steps.
 */
#include "config.h"

#define OPM_FLASH_STATISTICS 1

#define BOOST_TEST_MODULE PtFlashSlowTrials
#include <boost/test/unit_test.hpp>

#include <opm/material/constraintsolvers/FlashStatistics.hpp>
#include <opm/material/constraintsolvers/PTFlash.hpp>
#include <opm/material/constraintsolvers/PTFlashMethod.hpp>
#include <opm/material/fluidstates/CompositionalFluidState.hpp>
#include <opm/material/fluidsystems/GenericOilGasWaterFluidSystem.hpp>

#include <array>

using Scalar = double;
constexpr int numComponents = 3;
using FluidSystem = Opm::GenericOilGasWaterFluidSystem<Scalar, numComponents, false>;
using FluidState = Opm::CompositionalFluidState<Scalar, FluidSystem>;
using PtFlash = Opm::PTFlash<Scalar, FluidSystem>;

namespace {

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

} // namespace

BOOST_GLOBAL_FIXTURE(Fixture);

BOOST_AUTO_TEST_CASE(TrialsCrossTheSlowCurve)
{
    const std::array<Scalar, numComponents> z{0.1, 0.3, 0.6};
    // pressure [bar], temperature [K]: states of the map 1-300 bar x 250-600 K
    // (2 bar, 2 K) whose test took 43-58 steps; all liquid by Li's label.
    const std::array<std::array<Scalar, 2>, 5> states{
        {{87, 568}, {103, 542}, {105, 538}, {97, 554}, {167, 366}}};
    for (const auto& [pressure, temperature] : states) {
        BOOST_TEST_CONTEXT("p " << pressure << " bar, T " << temperature << " K")
        {
            FluidState fs;
            for (unsigned phaseIdx = 0; phaseIdx < FluidSystem::numPhases; ++phaseIdx) {
                fs.setPressure(phaseIdx, pressure * 1e5);
            }
            fs.setTemperature(temperature);
            for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
                fs.setMoleFraction(compIdx, z[compIdx]);
            }
            for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
                fs.setKvalue(compIdx, fs.wilsonK_(compIdx, 0));
            }
            fs.setLvalue(-1.0);

            auto& statistics = Opm::FlashStatistics::get();
            statistics.reset();
            const bool single = PtFlash::flash_solve_scalar(fs, Opm::PTFlashMethod::SsiNewton, 1e-8,
                                                            /*eosRegionIdx=*/0, 0);
            BOOST_CHECK(single);
            BOOST_CHECK_EQUAL(fs.L(), 1.0);
            BOOST_CHECK_EQUAL(statistics.stabilityTests, 1);
            BOOST_CHECK_LT(statistics.stabilityIterations, 30);
        }
    }
}
