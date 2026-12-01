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
 * \brief A cold two-phase flash next to the critical point of a methane-rich
 *        C1/nC10 feed, where Newton does not converge from the ratios that
 *        substitution hands it and the substitution that takes over shrinks
 *        its steps by a factor close to one.
 *
 * The hybrid method must still find the split (z = 0.9 / 0.1 at 373.2 bar
 * and 368.6 K: L = 0.20370, x_C1 = 0.85442, y_C1 = 0.91166, next to its
 * neighbours on the same isobar, L = 0.2785 at 362.7 K and single phase at
 * 374.6 K), instead of failing after 100 plain substitution steps.
 */
#include "config.h"

#define BOOST_TEST_MODULE PtFlashNearCriticalFallback
#include <boost/test/unit_test.hpp>

#include <opm/material/components/C1.hpp>
#include <opm/material/components/C10.hpp>
#include <opm/material/constraintsolvers/PTFlash.hpp>
#include <opm/material/constraintsolvers/PTFlashMethod.hpp>
#include <opm/material/densead/Evaluation.hpp>
#include <opm/material/fluidstates/CompositionalFluidState.hpp>
#include <opm/material/fluidsystems/GenericOilGasWaterFluidSystem.hpp>

using Scalar = double;
using FluidSystem = Opm::GenericOilGasWaterFluidSystem<Scalar, 2, false>;
using PtFlash = Opm::PTFlash<Scalar, FluidSystem>;

namespace {

template <class Component>
void registerComponent()
{
    FluidSystem::addComponent(FluidSystem::ComponentParam{Component::name(),
                                                          Component::molarMass() * 1e3,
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

BOOST_AUTO_TEST_CASE(HybridFindsTheSplitNextToTheCriticalPoint)
{
    // The pressure and the methane fraction carry derivatives, as in a simulator.
    using Evaluation = Opm::DenseAd::Evaluation<Scalar, 3>;
    Opm::CompositionalFluidState<Evaluation, FluidSystem> fs;
    const auto pressure = Evaluation::createVariable(37322033.898305088, 0);
    for (unsigned phaseIdx = 0; phaseIdx < FluidSystem::numPhases; ++phaseIdx) {
        fs.setPressure(phaseIdx, pressure);
    }
    fs.setTemperature(Evaluation(368.64406779661016));
    const auto methane = Evaluation::createVariable(0.9, 1);
    fs.setMoleFraction(0, methane);
    fs.setMoleFraction(1, 1.0 - methane);
    for (int compIdx = 0; compIdx < 2; ++compIdx) {
        fs.setKvalue(compIdx, fs.wilsonK_(compIdx, /*eosRegionIdx=*/0));
    }
    fs.setLvalue(-1.0);

    bool single_phase = true;
    BOOST_REQUIRE_NO_THROW(
        single_phase = PtFlash::solve(fs, Opm::PTFlashMethod::SsiNewton, 1e-8, /*eosRegionIdx=*/0));
    BOOST_CHECK(!single_phase);
    BOOST_CHECK_SMALL(Opm::getValue(fs.L()) - 0.20370, 1e-4);
    BOOST_CHECK_SMALL(Opm::getValue(fs.moleFraction(FluidSystem::oilPhaseIdx, 0)) - 0.85442, 1e-4);
    BOOST_CHECK_SMALL(Opm::getValue(fs.moleFraction(FluidSystem::gasPhaseIdx, 0)) - 0.91166, 1e-4);
}
