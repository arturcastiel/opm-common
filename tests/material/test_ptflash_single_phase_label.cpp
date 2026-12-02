// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
/*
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
 * \brief The label of a single phase where the cubic has a liquid and a vapour
 *        root: near-pure CO2 below its critical temperature is a vapour below
 *        its saturation pressure and a liquid above it, whatever Li's
 *        pseudo-critical temperature says.
 */
#include "config.h"

#define BOOST_TEST_MODULE PtFlashSinglePhaseLabel
#include <boost/test/unit_test.hpp>

#include <opm/material/components/C1.hpp>
#include <opm/material/components/N2.hpp>
#include <opm/material/components/SimpleCO2.hpp>
#include <opm/material/constraintsolvers/PTFlash.hpp>
#include <opm/material/constraintsolvers/PTFlashMethod.hpp>
#include <opm/material/densead/Evaluation.hpp>
#include <opm/material/fluidstates/CompositionalFluidState.hpp>
#include <opm/material/fluidsystems/GenericOilGasWaterFluidSystem.hpp>

namespace {

using Scalar = double;
using FluidSystem = Opm::GenericOilGasWaterFluidSystem<Scalar, 3, false>;
using Eval = Opm::DenseAd::Evaluation<Scalar, 3>;
using State = Opm::CompositionalFluidState<Eval, FluidSystem>;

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

struct Fixture
{
    Fixture()
    {
        FluidSystem::init();
        registerComponent<Opm::SimpleCO2<Scalar>>();
        registerComponent<Opm::C1<Scalar>>();
        registerComponent<Opm::N2<Scalar>>();
    }
};

BOOST_GLOBAL_FIXTURE(Fixture);

// The liquid fraction and the density of the phase the label chose, at (p, T)
// for CO2/C1/N2 0.99/0/0.01.
std::pair<Scalar, Scalar> flash(Scalar p, Scalar T)
{
    State fs;
    for (unsigned phaseIdx = 0; phaseIdx < 2; ++phaseIdx) {
        fs.setPressure(phaseIdx, p);
    }
    const std::array<Scalar, 3> z{0.99, 0.0, 0.01};
    for (int c = 0; c < 3; ++c) {
        fs.setMoleFraction(c, z[c]);
    }
    fs.setTemperature(T);
    for (int c = 0; c < 3; ++c) {
        fs.setKvalue(c, fs.wilsonK_(c, 0));
    }
    fs.setLvalue(-1.0);
    Opm::PTFlash<Scalar, FluidSystem>::solve(fs, Opm::PTFlashMethod::SsiNewton, 1e-10, 0);
    const Scalar L = Opm::getValue(fs.L());
    const unsigned phaseIdx = L > 0.5 ? FluidSystem::oilPhaseIdx : FluidSystem::gasPhaseIdx;
    typename FluidSystem::template ParameterCache<Eval> cache(0);
    cache.updatePhase(fs, phaseIdx);
    return {L, Opm::getValue(FluidSystem::density(fs, cache, phaseIdx))};
}

} // namespace

BOOST_AUTO_TEST_CASE(ColdCO2VapourBelowSaturation)
{
    // 35 bar, 5 C: below the saturation pressure (about 40 bar): a vapour of
    // about 93 kg/m3 (independent Peng-Robinson), not the liquid root (838).
    const auto [L, density] = flash(35e5, 278.15);
    BOOST_CHECK_EQUAL(L, 0.0);
    BOOST_CHECK_LT(density, 200.0);
}

BOOST_AUTO_TEST_CASE(ColdCO2LiquidAboveSaturation)
{
    // 60 bar, 15 C: above the saturation pressure (about 51 bar): a liquid
    const auto [L, density] = flash(60e5, 288.15);
    BOOST_CHECK_EQUAL(L, 1.0);
    BOOST_CHECK_GT(density, 600.0);
}

BOOST_AUTO_TEST_CASE(SupercriticalKeepsLisLabel)
{
    // 80 bar, 40 C: one root; the label is Li's (vapour, T above Tc_Li)
    const auto [L, density] = flash(80e5, 313.15);
    BOOST_CHECK_EQUAL(L, 0.0);
    BOOST_CHECK_GT(density, 100.0);
}
