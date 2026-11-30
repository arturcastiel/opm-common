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
 * \brief A split whose stability ratios Newton collapses onto the feed is
 *        found from Wilson's ratios.
 *
 * C1/C10 (0.632, 0.368) at 143.6 bar and 550.5 K, next to the critical point
 * of the mixture, has one cubic root. Its tangent-plane distance has a
 * minimum of -5.0e-5 at a C1 fraction of 0.7046 and a second, shallow one of
 * -2.9e-9 at 0.6298, next to the feed. The liquid-like trial ends near the
 * shallow one, so the ratios of the two trials are close to one (1.120 for
 * C1), and Newton collapses the split from them onto the feed; substitution
 * does not finish it within its limit. From Wilson's ratios the split
 * converges. Started warm (a split of a neighbouring state, as in a
 * simulation) and cold. The split of an independent Peng-Robinson flash:
 * L = 0.7714361, x_C1 = 0.6125386, y_C1 = 0.6982215, 8.3e-6 RT below the feed.
 */
#include "config.h"

#define BOOST_TEST_MODULE PtFlashRetryWilsonSplit
#include <boost/test/unit_test.hpp>

#include <opm/material/components/C1.hpp>
#include <opm/material/components/C10.hpp>
#include <opm/material/constraintsolvers/PTFlash.hpp>
#include <opm/material/constraintsolvers/PTFlashMethod.hpp>
#include <opm/material/fluidstates/CompositionalFluidState.hpp>
#include <opm/material/fluidsystems/GenericOilGasWaterFluidSystem.hpp>

#include <array>

using Scalar = double;
using FluidSystem = Opm::GenericOilGasWaterFluidSystem<Scalar, 2, false>;
constexpr int numComponents = FluidSystem::numComponents;

namespace {

template <class Component>
void registerComponent()
{
    using CompParam = typename FluidSystem::ComponentParam;
    FluidSystem::addComponent(CompParam{Component::name(),
                                        Component::molarMass(),
                                        Component::criticalTemperature(),
                                        Component::criticalPressure(),
                                        Component::criticalVolume(),
                                        Component::acentricFactor()});
}

struct Fixture
{
    Fixture()
    {
        FluidSystem::init();
        registerComponent<Opm::C1<Scalar>>();
        registerComponent<Opm::C10<Scalar>>();
        FluidSystem::setInteractionCoefficients({0.0411});
    }
};

} // anonymous namespace

BOOST_GLOBAL_FIXTURE(Fixture);

namespace {

void checkSplit(const bool warm)
{
    using ScalarFluidState = Opm::CompositionalFluidState<Scalar, FluidSystem>;
    using Flash = Opm::PTFlash<Scalar, FluidSystem>;
    constexpr Scalar pressure = 14358603.855817107;
    constexpr std::array<Scalar, numComponents> z{0.63212261563761707, 0.36787738436238288};
    // the split of a neighbouring state
    constexpr std::array<Scalar, numComponents> warm_K{1.0739207214409845, 0.87200052236831882};

    ScalarFluidState fs;
    fs.setPressure(FluidSystem::oilPhaseIdx, pressure);
    fs.setPressure(FluidSystem::gasPhaseIdx, pressure);
    fs.setTemperature(550.47081207823305);
    for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
        fs.setMoleFraction(compIdx, z[compIdx]);
        fs.setKvalue(compIdx, warm ? warm_K[compIdx] : fs.wilsonK_(compIdx, 0));
    }
    fs.setLvalue(warm ? 0.95730390821070366 : -1.0);

    bool single = true;
    BOOST_CHECK_NO_THROW(
        single = Flash::flash_solve_scalar(fs, Opm::PTFlashMethod::SsiNewton, 1e-8,
                                           /*eosRegionIdx=*/0));
    BOOST_REQUIRE(!single);
    // the split of the independent flash
    BOOST_CHECK_SMALL(fs.L() - 0.7714361, 1e-6);
    BOOST_CHECK_SMALL(fs.moleFraction(FluidSystem::oilPhaseIdx, 0) - 0.6125386, 1e-6);
    BOOST_CHECK_SMALL(fs.moleFraction(FluidSystem::gasPhaseIdx, 0) - 0.6982215, 1e-6);
}

} // anonymous namespace

BOOST_AUTO_TEST_CASE(WarmStartSplitsFromWilsonRatios)
{
    checkSplit(/*warm=*/true);
}

BOOST_AUTO_TEST_CASE(ColdStartSplitsFromWilsonRatios)
{
    checkSplit(/*warm=*/false);
}
