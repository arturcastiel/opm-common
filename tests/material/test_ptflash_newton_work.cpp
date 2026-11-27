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
 * \brief The work of a Newton split that has no split to find.
 *
 * A warm start of a six-component SPE5 mixture whose stored ratios and
 * liquid fraction come from a two-phase neighbour, at a state that is a
 * single liquid (215.7 bar, 532 K). Newton cannot converge from there; the
 * hybrid method falls back to substitution and the stability test, and the
 * state is single-phase liquid. Newton must give up after a bounded number
 * of evaluations: the plain Newton takes 40 here.
 */
#include "config.h"

#define OPM_FLASH_STATISTICS 1
#define BOOST_TEST_MODULE PtFlashNewtonWork
#include <boost/test/unit_test.hpp>

#include <opm/material/constraintsolvers/FlashStatistics.hpp>
#include <opm/material/constraintsolvers/PTFlash.hpp>
#include <opm/material/constraintsolvers/PTFlashMethod.hpp>
#include <opm/material/densead/Evaluation.hpp>
#include <opm/material/fluidstates/CompositionalFluidState.hpp>
#include <opm/material/fluidsystems/GenericOilGasWaterFluidSystem.hpp>

#include <array>
#include <vector>

using Scalar = double;
constexpr int numComponents = 6;
using FluidSystem = Opm::GenericOilGasWaterFluidSystem<Scalar, numComponents, false>;
using PtFlash = Opm::PTFlash<Scalar, FluidSystem>;

namespace {

// SPE5 pseudo-components (Killough and Kossack 1987) in SI, with the
// interaction coefficients of methane and propane with the two heaviest.
struct Fixture
{
    Fixture()
    {
        FluidSystem::init();
        using Param = FluidSystem::ComponentParam;
        FluidSystem::addComponent(Param{"S1", 16.04, 190.56, 4.6043e6, 0.0998, 0.013});
        FluidSystem::addComponent(Param{"S3", 44.10, 369.83, 4.2493e6, 0.2005, 0.1524});
        FluidSystem::addComponent(Param{"S6", 86.18, 507.44, 3.0123e6, 0.3698, 0.3007});
        FluidSystem::addComponent(Param{"S10", 142.29, 617.67, 2.0960e6, 0.6297, 0.4885});
        FluidSystem::addComponent(Param{"S15", 206.00, 705.56, 1.3790e6, 1.0423, 0.6500});
        FluidSystem::addComponent(Param{"S20", 282.00, 766.67, 1.1170e6, 1.3412, 0.8500});
        std::array<std::array<Scalar, numComponents>, numComponents> k{};
        k[4][0] = k[5][0] = 0.05;
        k[4][1] = k[5][1] = 0.005;
        std::vector<Scalar> bic;
        for (int row = 1; row < numComponents; ++row) {
            for (int col = 0; col < row; ++col) {
                bic.push_back(k[row][col]);
            }
        }
        FluidSystem::setInteractionCoefficients(std::move(bic));
    }
};

} // anonymous namespace

BOOST_GLOBAL_FIXTURE(Fixture);

BOOST_AUTO_TEST_CASE(NewtonWithoutASplitGivesUpEarly)
{
    using Evaluation = Opm::DenseAd::Evaluation<Scalar, numComponents + 1>;
    constexpr std::array<Scalar, numComponents> z{0.635, 0.115, 0.05, 0.10, 0.075, 0.025};
    constexpr std::array<Scalar, numComponents> K{1.2676406789207975,
                                                  0.95941633903697265,
                                                  0.69632798801233109,
                                                  0.48024855752063061,
                                                  0.31567643900143849,
                                                  0.21715333210411331};
    Opm::CompositionalFluidState<Evaluation, FluidSystem> fs;
    const auto pressure = Evaluation::createVariable(21566666.666666664, 0);
    for (unsigned phaseIdx = 0; phaseIdx < FluidSystem::numPhases; ++phaseIdx) {
        fs.setPressure(phaseIdx, pressure);
    }
    fs.setTemperature(Evaluation(532.0));
    Evaluation last = 1.0;
    for (int compIdx = 0; compIdx < numComponents - 1; ++compIdx) {
        const auto zc = Evaluation::createVariable(z[compIdx], compIdx + 1);
        fs.setMoleFraction(compIdx, zc);
        last -= zc;
    }
    fs.setMoleFraction(numComponents - 1, last);
    for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
        fs.setKvalue(compIdx, K[compIdx]);
    }
    fs.setLvalue(0.80151698608052435);

    auto& statistics = Opm::FlashStatistics::get();
    statistics.reset();
    bool single_phase = false;
    BOOST_REQUIRE_NO_THROW(
        single_phase = PtFlash::solve(fs, Opm::PTFlashMethod::SsiNewton, 1e-8, /*eosRegionIdx=*/0));
    BOOST_CHECK(single_phase);
    BOOST_CHECK_EQUAL(Opm::getValue(fs.L()), 1.0);
    BOOST_TEST_MESSAGE("Newton evaluations " << statistics.newtonIterations
                       << ", substitution steps " << statistics.ssiIterations);
    BOOST_CHECK_LE(statistics.newtonIterations, 100);
}
