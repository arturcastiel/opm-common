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
 * \brief A P-H answer of the combined Newton stage just inside the two-phase
 *        region, started from a single-phase liquid.
 *
 * A C1/C10 feed (k = 0.0411) at 181 bar, h = -8500 J/mol, started from the
 * liquid it is at 379.55 K: the combined stage solves the enthalpy of the
 * feed as one phase, at 386.8684 K. The mixture is two-phase there
 * (L = 0.9989), and the enthalpy of that split misses h by less than the
 * 1 J/mol acceptance, so the flash there seemed to confirm it; the root of
 * the split lies 1.0e-3 K lower, at 386.867389 K. An answer has to have the
 * phase state the flash finds at it.
 */
#include "config.h"

#define BOOST_TEST_MODULE PhFlashPhaseState
#include <boost/test/unit_test.hpp>

#include <opm/material/components/C1.hpp>
#include <opm/material/components/C10.hpp>
#include <opm/material/components/ComponentCp.hpp>
#include <opm/material/constraintsolvers/PHFlash.hpp>
#include <opm/material/constraintsolvers/PTFlash.hpp>
#include <opm/material/constraintsolvers/PTFlashMethod.hpp>
#include <opm/material/densead/Evaluation.hpp>
#include <opm/material/fluidstates/CompositionalFluidState.hpp>
#include <opm/material/fluidsystems/GenericOilGasWaterFluidSystem.hpp>

#include <array>
#include <cmath>

using Scalar = double;
using FluidSystem = Opm::GenericOilGasWaterFluidSystem<Scalar, 2, false>;
using Evaluation = Opm::DenseAd::Evaluation<Scalar, 3>;
using FluidState = Opm::CompositionalFluidState<Evaluation, FluidSystem>;
using PtFlash = Opm::PTFlash<Scalar, FluidSystem>;
using PhFlash = Opm::PHFlash<Scalar, FluidSystem>;

namespace {

template <class Component>
void registerComponent()
{
    using CompParam = typename FluidSystem::ComponentParam;
    FluidSystem::addComponent(CompParam{Component::name(), Component::molarMass(),
                                        Component::criticalTemperature(),
                                        Component::criticalPressure(),
                                        Component::criticalVolume(),
                                        Component::acentricFactor()});
}

FluidState stateAt(const double p, const double T)
{
    FluidState fs;
    fs.setPressure(FluidSystem::oilPhaseIdx, Evaluation::createVariable(p, 0));
    fs.setPressure(FluidSystem::gasPhaseIdx, Evaluation::createVariable(p, 0));
    fs.setTemperature(T);
    fs.setMoleFraction(0, 0.5);
    fs.setMoleFraction(1, 0.5);
    for (int c = 0; c < 2; ++c) {
        fs.setKvalue(c, fs.wilsonK_(c, 0));
    }
    fs.setLvalue(-1.0);
    return fs;
}

PhFlash::Config config()
{
    PhFlash::Config cfg;
    cfg.cpTable = {Opm::C1<Scalar>::idealGasHeatCapacityPolynomial(),
                   Opm::C10<Scalar>::idealGasHeatCapacityPolynomial()};
    cfg.model = Opm::EnthalpyModel::eos_departure;
    cfg.tempMin = 250.;
    cfg.tempMax = 600.;
    cfg.newtonStart = true;
    return cfg;
}

} // namespace

BOOST_AUTO_TEST_CASE(SinglePhaseSolutionInsideTwoPhaseRegion)
{
    FluidSystem::init();
    registerComponent<Opm::C1<Scalar>>();
    registerComponent<Opm::C10<Scalar>>();
    FluidSystem::setInteractionCoefficients({0.0411});

    constexpr double p = 181e5;
    constexpr double h = -8500.;

    // the reference: the bracket search alone, tight
    auto tight = config();
    tight.newtonStart = false;
    tight.temperatureTolerance = 1e-9;
    auto reference = stateAt(p, 425.);
    BOOST_REQUIRE(PhFlash::solve(reference, h, tight, Opm::PTFlashMethod::SsiNewton, 1e-11, 0));
    const double Tref = Opm::getValue(reference.temperature(0));
    const double Lref = Opm::getValue(reference.L());
    BOOST_REQUIRE(Lref > 0.99 && Lref < 1.0);

    // from the liquid the feed is at 379.55 K
    auto fs = stateAt(p, 379.549627425);
    PtFlash::solve(fs, Opm::PTFlashMethod::SsiNewton, 1e-8, 0);
    BOOST_REQUIRE(Opm::getValue(fs.L()) == 1.0);
    BOOST_REQUIRE(PhFlash::solve(fs, h, config(), Opm::PTFlashMethod::SsiNewton, 1e-8, 0));
    BOOST_CHECK_SMALL(Opm::getValue(fs.temperature(0)) - Tref, 1e-6);
    BOOST_CHECK_SMALL(Opm::getValue(fs.L()) - Lref, 1e-6);
}
