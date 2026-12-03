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
 * \brief The warm start of the P-T flash predicted from a cell's previous
 *        answer and its derivatives.
 */
#define OPM_FLASH_STATISTICS 1
#include "config.h"

#define BOOST_TEST_MODULE PtFlashPredictedWarmStart
#include <boost/test/unit_test.hpp>

#include <opm/material/components/C1.hpp>
#include <opm/material/components/SimpleCO2.hpp>
#include <opm/material/constraintsolvers/FlashStatistics.hpp>
#include <opm/material/constraintsolvers/PTFlash.hpp>
#include <opm/material/constraintsolvers/PTFlashMethod.hpp>
#include <opm/material/densead/Evaluation.hpp>
#include <opm/material/eos/CubicEOS.hpp>
#include <opm/material/fluidstates/CompositionalFluidState.hpp>
#include <opm/material/fluidsystems/GenericOilGasWaterFluidSystem.hpp>

#include <array>
#include <cmath>
#include <cstring>

using Scalar = double;
using PTFlashMethod = Opm::PTFlashMethod;
using FluidSystem = Opm::GenericOilGasWaterFluidSystem<Scalar, 3, false>;

namespace {

// CO2, methane and a heavy pseudo-component (SPE5's C20+ fraction): at low
// temperature the heavy component's liquid coefficient lies below the clamp
// of CubicEOS.
struct Fixture
{
    Fixture()
    {
        using CompParam = typename FluidSystem::ComponentParam;
        FluidSystem::init();
        FluidSystem::addComponent(CompParam{Opm::SimpleCO2<Scalar>::name(),
                                            Opm::SimpleCO2<Scalar>::molarMass(),
                                            Opm::SimpleCO2<Scalar>::criticalTemperature(),
                                            Opm::SimpleCO2<Scalar>::criticalPressure(),
                                            Opm::SimpleCO2<Scalar>::criticalVolume(),
                                            Opm::SimpleCO2<Scalar>::acentricFactor()});
        FluidSystem::addComponent(CompParam{Opm::C1<Scalar>::name(),
                                            Opm::C1<Scalar>::molarMass(),
                                            Opm::C1<Scalar>::criticalTemperature(),
                                            Opm::C1<Scalar>::criticalPressure(),
                                            Opm::C1<Scalar>::criticalVolume(),
                                            Opm::C1<Scalar>::acentricFactor()});
        FluidSystem::addComponent(CompParam{"C20", 0.282, 766.67, 1.1170e6, 1.3412, 0.85});
        // CO2-C1, CO2-C20, C1-C20 (lower triangle by rows)
        FluidSystem::setInteractionCoefficients({0.1, 0.1, 0.05});
    }
};

} // anonymous namespace

BOOST_GLOBAL_FIXTURE(Fixture);

namespace {

constexpr int numComponents = FluidSystem::numComponents;
using Evaluation = Opm::DenseAd::Evaluation<Scalar, numComponents + 1>;
using FluidState = Opm::CompositionalFluidState<Evaluation, FluidSystem>;
using ScalarFluidState = Opm::CompositionalFluidState<Scalar, FluidSystem>;
using PtFlash = Opm::PTFlash<Scalar, FluidSystem>;
using ComponentVector = Dune::FieldVector<Scalar, numComponents>;

constexpr Scalar flashTolerance = 1.e-8;
constexpr std::array<Scalar, numComponents> feed {0.6, 0.2, 0.2};

// Pressure and the first two mole fractions carry derivatives, as primary variables.
FluidState makeState(const Scalar pressure, const Scalar temperature,
                     const std::array<Scalar, numComponents>& K, const Scalar L)
{
    FluidState fs;
    for (unsigned phaseIdx = 0; phaseIdx < FluidSystem::numPhases; ++phaseIdx) {
        fs.setPressure(phaseIdx, Evaluation::createVariable(pressure, 0));
    }
    fs.setTemperature(temperature);
    Evaluation last = 1.0;
    for (int compIdx = 0; compIdx < numComponents - 1; ++compIdx) {
        const auto z = Evaluation::createVariable(feed[compIdx], compIdx + 1);
        fs.setMoleFraction(compIdx, z);
        last -= z;
    }
    fs.setMoleFraction(numComponents - 1, last);
    for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
        fs.setKvalue(compIdx, K[compIdx]);
    }
    fs.setLvalue(L);
    return fs;
}

FluidState makeColdState(const Scalar pressure, const Scalar temperature)
{
    auto fs = makeState(pressure, temperature, {1., 1., 1.}, -1.);
    for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
        fs.setKvalue(compIdx, fs.wilsonK_(compIdx, /*eosRegionIdx=*/0));
    }
    return fs;
}

} // anonymous namespace

// A warm start from the previous answer and its derivatives: the first-order
// prediction starts closer than the previous K and L, and the flash still
// ends at the answer of a cold start.
BOOST_AUTO_TEST_CASE(PredictedWarmStartReachesTheColdAnswer)
{
    constexpr Scalar pressure = 60.e5;
    constexpr Scalar temperature = 300.0;
    auto previous = makeColdState(pressure, temperature);
    BOOST_REQUIRE(!PtFlash::solve(previous, PTFlashMethod::SsiNewton, flashTolerance, 0));
    for (const Scalar relativeChange : {1e-3, 1e-2, 0.3}) {
        BOOST_TEST_CONTEXT("relative pressure change " << relativeChange)
        {
            const Scalar next_pressure = pressure * (1 + relativeChange);
            auto cold = makeColdState(next_pressure, temperature);
            BOOST_REQUIRE(!PtFlash::solve(cold, PTFlashMethod::SsiNewton, flashTolerance, 0));

            std::array<Scalar, numComponents> K;
            for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
                K[compIdx] = Opm::getValue(previous.K(compIdx));
            }
            auto warm = makeState(next_pressure, temperature, K, Opm::getValue(previous.L()));
            Opm::FlashStatistics::get().reset();
            BOOST_REQUIRE(!PtFlash::solve(warm, PTFlashMethod::SsiNewton, flashTolerance, 0));
            const auto warm_steps = Opm::FlashStatistics::get().ssiIterations;

            auto predicted = makeState(next_pressure, temperature, {1., 1., 1.}, -1.);
            Opm::FlashStatistics::get().reset();
            BOOST_REQUIRE(!PtFlash::solve(predicted, previous, PTFlashMethod::SsiNewton,
                                          flashTolerance, 0));
            const auto predicted_steps = Opm::FlashStatistics::get().ssiIterations;
            BOOST_CHECK_EQUAL(Opm::FlashStatistics::get().stabilityTests, 0);
            BOOST_CHECK_SMALL(Opm::getValue(predicted.L() - cold.L()), 1e-7);
            BOOST_CHECK_SMALL(predicted.L().derivative(0) - cold.L().derivative(0),
                              1e-6 * std::abs(cold.L().derivative(0)));
            if (relativeChange < 0.1) {
                BOOST_CHECK_LE(predicted_steps, warm_steps);
            }
        }
    }
}

// Keeping only what the prediction reads of the previous answer gives the
// flash the same start: the same answer to the bit, derivatives included,
// whether the prediction is taken or not (the largest change).
BOOST_AUTO_TEST_CASE(PreviousAnswerGivesTheSameBits)
{
    constexpr Scalar pressure = 60.e5;
    constexpr Scalar temperature = 300.0;
    auto previous = makeColdState(pressure, temperature);
    BOOST_REQUIRE(!PtFlash::solve(previous, PTFlashMethod::SsiNewton, flashTolerance, 0));
    const PtFlash::PreviousAnswer<Evaluation> kept(previous);
    const auto sameBits = [](const Evaluation& a, const Evaluation& b)
    {
        return std::memcmp(&a, &b, sizeof(Evaluation)) == 0;
    };
    for (const Scalar relativeChange : {1e-3, 1e-2, 0.3, 3.0}) {
        BOOST_TEST_CONTEXT("relative pressure change " << relativeChange)
        {
            const Scalar next_pressure = pressure * (1 + relativeChange);
            auto fromState = makeState(next_pressure, temperature, {1., 1., 1.}, -1.);
            auto fromKept = fromState;
            const bool singleFromState = PtFlash::solve(fromState, previous, PTFlashMethod::SsiNewton,
                                                        flashTolerance, 0);
            const bool singleFromKept = PtFlash::solve(fromKept, kept, PTFlashMethod::SsiNewton,
                                                       flashTolerance, 0);
            BOOST_CHECK_EQUAL(singleFromState, singleFromKept);
            BOOST_CHECK(sameBits(fromState.L(), fromKept.L()));
            for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
                BOOST_CHECK(sameBits(fromState.K(compIdx), fromKept.K(compIdx)));
                for (const unsigned phaseIdx : {FluidSystem::oilPhaseIdx, FluidSystem::gasPhaseIdx}) {
                    BOOST_CHECK(sameBits(fromState.moleFraction(phaseIdx, compIdx),
                                         fromKept.moleFraction(phaseIdx, compIdx)));
                }
            }
        }
    }
}
