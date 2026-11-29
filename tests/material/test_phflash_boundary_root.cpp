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
 * \brief A P-H root on the lower end of the search interval, approached by
 *        the Newton stage on T from 1 K above it.
 *
 * A methane-rich C1/C10 feed at 192 bar is two-phase at 250 K, the lower end
 * of the search interval, and the specified enthalpy is that of the flash
 * there. From 251 K, with the ratios and liquid fraction of that flash, the
 * Newton stage on T steps onto the end of the interval. A trial there that
 * takes a split on without its stability test has a residual that differs
 * from that of the full flash within the tolerance of the isothermal flash;
 * where it points past the end, the stage has to decide on the full flash,
 * not give up.
 */
#include "config.h"

#define BOOST_TEST_MODULE PhFlashBoundaryRoot
#include <boost/test/unit_test.hpp>

#include <opm/material/components/C1.hpp>
#include <opm/material/components/C10.hpp>
#include <opm/material/components/ComponentCp.hpp>
#include <opm/material/constraintsolvers/MixtureEnthalpy.hpp>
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
constexpr int numComponents = FluidSystem::numComponents;
using Evaluation = Opm::DenseAd::Evaluation<Scalar, numComponents + 1>;
using FluidState = Opm::CompositionalFluidState<Evaluation, FluidSystem>;
using PtFlash = Opm::PTFlash<Scalar, FluidSystem>;
using PhFlash = Opm::PHFlash<Scalar, FluidSystem>;
using Enthalpy = Opm::MixtureEnthalpy<Scalar, FluidSystem>;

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

constexpr double pressure = 1e5 * (5.0 + 395.0 * 28.0 / 59.0); // [Pa], about 192.5 bar
constexpr std::array<double, numComponents> z = {0.9, 0.1};
constexpr double ptTolerance = 1e-8;
constexpr auto method = Opm::PTFlashMethod::SsiNewton;

// The state at temperature T: pressure and the first mole fraction carry
// derivatives, Wilson's ratios, no phase split.
FluidState stateAt(const double T)
{
    FluidState fs;
    const Evaluation p = Evaluation::createVariable(pressure, 0);
    for (unsigned phaseIdx = 0; phaseIdx < FluidSystem::numPhases; ++phaseIdx) {
        fs.setPressure(phaseIdx, p);
    }
    fs.setTemperature(Evaluation(T));
    const Evaluation z0 = Evaluation::createVariable(z[0], 1);
    fs.setMoleFraction(0, z0);
    fs.setMoleFraction(1, 1.0 - z0);
    for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
        fs.setKvalue(compIdx, fs.wilsonK_(compIdx, 0));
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
    cfg.tempMin = 250.0;
    cfg.tempMax = 600.0;
    cfg.newtonStart = true;
    return cfg;
}

} // anonymous namespace

BOOST_FIXTURE_TEST_CASE(RootOnLowerEndFromWarmStart, Fixture)
{
    const auto cfg = config();
    constexpr double Tstar = 250.0;

    // The specified enthalpy: that of the cold flash at the lower end.
    FluidState reference = stateAt(Tstar);
    BOOST_REQUIRE(!PtFlash::solve(reference, method, ptTolerance, /*eosRegionIdx=*/0));
    const double Lstar = Opm::getValue(reference.L());
    BOOST_REQUIRE(Lstar > 0.0 && Lstar < 1.0);
    const double hSpec = Enthalpy::mixtureEnthalpy(reference, cfg.cpTable, /*eosRegionIdx=*/0,
                                                   cfg.model);

    // From 1 K above, with the ratios and liquid fraction of that flash.
    FluidState fs = stateAt(Tstar + 1.0);
    for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
        fs.setKvalue(compIdx, Opm::getValue(reference.K(compIdx)));
    }
    fs.setLvalue(Lstar);

    BOOST_REQUIRE(PhFlash::solve(fs, hSpec, cfg, method, ptTolerance, /*eosRegionIdx=*/0));
    BOOST_CHECK_SMALL(Opm::getValue(fs.temperature(0)) - Tstar, 1e-5);
    BOOST_CHECK_SMALL(Opm::getValue(fs.L()) - Lstar, 1e-5);
}
