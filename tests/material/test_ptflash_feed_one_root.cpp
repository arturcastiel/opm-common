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
 * \brief A stability test evaluates a feed whose cubic has one real root once.
 *
 * The undersaturated oil of the 2D compositional decks (CO2, C1, C10 at
 * 0.1, 0.3, 0.6; no interaction coefficients) at 423.15 K and 250 bar is
 * single-phase, and its cubic has one real root: the feed on the liquid
 * root of the vapour-like trial is the feed on the vapour root of the
 * liquid-like trial. A cold flash labelled liquid makes one EOS update of
 * the feed, one per trial evaluation, and the two of flash_solve_scalar()'s
 * fugacity coefficients of the answer.
 */
#include "config.h"

#define OPM_FLASH_STATISTICS 1

#define BOOST_TEST_MODULE PtFlashFeedOneRoot
#include <boost/test/unit_test.hpp>

#include <opm/material/constraintsolvers/FlashStatistics.hpp>
#include <opm/material/constraintsolvers/PTFlash.hpp>
#include <opm/material/constraintsolvers/PTFlashMethod.hpp>
#include <opm/material/fluidstates/CompositionalFluidState.hpp>
#include <opm/material/fluidsystems/GenericOilGasWaterFluidSystem.hpp>

#include <dune/common/fvector.hh>

#include <array>

using Scalar = double;
constexpr int numComponents = 3;
using FluidSystem = Opm::GenericOilGasWaterFluidSystem<Scalar, numComponents, false>;
using FluidState = Opm::CompositionalFluidState<Scalar, FluidSystem>;
using PtFlash = Opm::PTFlash<Scalar, FluidSystem>;

namespace {

void registerComponents()
{
    using CP = FluidSystem::ComponentParam;
    FluidSystem::init();
    FluidSystem::addComponent(CP{"CO2", 44.00e-3, 304.128, 73.773e5, 0.09412, 0.22394});
    FluidSystem::addComponent(CP{"METHANE", 16.04e-3, 190.564, 45.992e5, 0.09863, 0.01142});
    FluidSystem::addComponent(CP{"DECANE", 142.28e-3, 617.7, 21.03e5, 0.60980, 0.4884});
    FluidSystem::setInteractionCoefficients({0.0, 0.0, 0.0});
}

//! A cold start at (p, T, z) whose incoming label is L.
FluidState coldStart(const Scalar p, const Scalar T, const std::array<Scalar, numComponents>& z,
                     const Scalar L)
{
    FluidState fs;
    for (unsigned phaseIdx = 0; phaseIdx < FluidSystem::numPhases; ++phaseIdx) {
        fs.setPressure(phaseIdx, p);
    }
    fs.setTemperature(T);
    for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
        fs.setMoleFraction(compIdx, z[compIdx]);
        fs.setKvalue(compIdx, fs.wilsonK_(compIdx, 0));
    }
    fs.setLvalue(L);
    return fs;
}

//! Li's label of a single phase with both roots evaluated by the label itself.
struct EvaluatedLabel : PtFlash
{
    static Scalar of(const FluidState& fs, const std::array<Scalar, ::numComponents>& z)
    {
        Dune::FieldVector<Scalar, ::numComponents> composition;
        for (int compIdx = 0; compIdx < ::numComponents; ++compIdx) {
            composition[compIdx] = z[compIdx];
        }
        return li_single_phase_label_(fs, composition, /*eosRegionIdx=*/0, /*verbosity=*/0);
    }
};

} // namespace

BOOST_AUTO_TEST_CASE(OneEvaluationOfTheFeed)
{
    registerComponents();

    const std::array<Scalar, numComponents> z{0.1, 0.3, 0.6};
    FluidState fs;
    for (unsigned phaseIdx = 0; phaseIdx < FluidSystem::numPhases; ++phaseIdx) {
        fs.setPressure(phaseIdx, 250e5);
    }
    fs.setTemperature(423.15);
    for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
        fs.setMoleFraction(compIdx, z[compIdx]);
        fs.setKvalue(compIdx, fs.wilsonK_(compIdx, 0));
    }
    // The label of a cell found liquid before: the test runs at once.
    fs.setLvalue(1.0);

    auto& statistics = Opm::FlashStatistics::get();
    statistics.reset();
    const bool single
        = PtFlash::flash_solve_scalar(fs, Opm::PTFlashMethod::SsiNewton, 1e-8, /*eosRegionIdx=*/0, 0);
    BOOST_CHECK(single);
    BOOST_CHECK_EQUAL(fs.L(), 1.0);
    BOOST_CHECK_EQUAL(statistics.stabilityTests, 1);
    // The label of the single phase (singleRootIsVapour_()) reads the feed's
    // liquid root from the test, which lies below the pseudo-critical volume:
    // it evaluates nothing.
    BOOST_CHECK_EQUAL(statistics.eosUpdates, statistics.stabilityIterations + 1 + 2);
}

// A near-pure CO2 vapour below Li's pseudo-critical temperature whose cubic has
// one root: the label needs both roots, and both are the test's one evaluation
// of the feed.
BOOST_AUTO_TEST_CASE(LabelOfAOneRootVapourFromTheTest)
{
    registerComponents();
    const std::array<Scalar, numComponents> z{0.99899999, 0.001, 1.e-8};
    FluidState fs = coldStart(60e5, 297.65, z, 0.0);
    auto& statistics = Opm::FlashStatistics::get();
    statistics.reset();
    const bool single
        = PtFlash::flash_solve_scalar(fs, Opm::PTFlashMethod::SsiNewton, 1e-8, /*eosRegionIdx=*/0, 0);
    BOOST_CHECK(single);
    BOOST_CHECK_EQUAL(fs.L(), 0.0);
    BOOST_CHECK_EQUAL(statistics.stabilityTests, 1);
    BOOST_CHECK_EQUAL(statistics.rachfordRiceSolves, 0);
    BOOST_CHECK_EQUAL(statistics.eosUpdates, statistics.stabilityIterations + 1 + 2);
    BOOST_CHECK_EQUAL(EvaluatedLabel::of(fs, z), 0.0);
}

// The label from the volumes the test hands it is Li's label with the roots
// evaluated again, on every single phase of a sweep in pressure across one
// and three roots, liquid and vapour branches, below and above Li's
// temperature.
BOOST_AUTO_TEST_CASE(LabelFromTheTestIsTheEvaluatedLabel)
{
    registerComponents();
    const std::array<std::array<Scalar, numComponents>, 4> feeds{{{0.99899999, 0.001, 1.e-8},
                                                                  {0.1, 0.3, 0.6},
                                                                  {0.6, 0.3, 0.1},
                                                                  {0.05, 0.9, 0.05}}};
    int labels = 0;
    int vapour = 0;
    int liquid = 0;
    for (const auto& z : feeds) {
        for (const Scalar T : {280.0, 297.65, 330.0, 423.15}) {
            for (Scalar p = 5e5; p <= 400e5; p += 5e5) {
                for (const Scalar L : {0.0, 1.0}) {
                    FluidState fs = coldStart(p, T, z, L);
                    auto& statistics = Opm::FlashStatistics::get();
                    statistics.reset();
                    bool single = false;
                    try {
                        single = PtFlash::flash_solve_scalar(fs, Opm::PTFlashMethod::SsiNewton, 1e-8,
                                                             /*eosRegionIdx=*/0, 0);
                    }
                    catch (const std::exception&) {
                        continue;
                    }
                    // a stable test, no split: the single phase has Li's label
                    if (!single || statistics.rachfordRiceSolves != 0) {
                        continue;
                    }
                    ++labels;
                    const Scalar evaluated = EvaluatedLabel::of(fs, z);
                    BOOST_CHECK_MESSAGE(fs.L() == evaluated,
                                        "p = " << p << ", T = " << T << ", z0 = " << z[0]
                                               << ": label " << fs.L() << ", evaluated "
                                               << evaluated);
                    (evaluated == 0.0 ? vapour : liquid) += 1;
                }
            }
        }
    }
    BOOST_TEST_MESSAGE(labels << " labels compared: " << vapour << " vapour, " << liquid << " liquid");
    BOOST_CHECK(vapour > 0);
    BOOST_CHECK(liquid > 0);
}
