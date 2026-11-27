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
 * \brief The warm start of the P-T flash from a cell's previous answer.
 *
 * A warm start (incoming 0 < L < 1) skips the stability test. Its split is
 * kept only when its Gibbs energy is below the feed's, which proves that one
 * phase is not the stable state.
 */
#define OPM_FLASH_STATISTICS 1
#include "config.h"

#define BOOST_TEST_MODULE PtFlashWarmStart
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

class ExposedPtFlash : public PtFlash
{
public:
    using PtFlash::splitIsBelowFeed_;
};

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

// 178 bar and 245.5 K: two-phase. The heavy component's liquid coefficient
// is below 1e-10.
constexpr Scalar clampPressure = 177.93e5;
constexpr Scalar clampTemperature = 245.517;
// The ratios and liquid fraction of the cell's answer at 3 % lower pressure.
constexpr std::array<Scalar, numComponents> clampSeedK {1.708, 0.7005, 0.003687};
constexpr Scalar clampSeedL = 0.6994;

} // anonymous namespace

// A warm split below the feed is kept: no stability test, no retry.
BOOST_AUTO_TEST_CASE(WarmSplitBelowTheFeedNeedsNoStabilityTest)
{
    auto cold = makeColdState(60.e5, 300.0);
    BOOST_REQUIRE(!PtFlash::solve(cold, PTFlashMethod::SsiNewton, flashTolerance, 0));
    std::array<Scalar, numComponents> K;
    for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
        K[compIdx] = Opm::getValue(cold.K(compIdx));
    }
    auto warm = makeState(60.6e5, 300.2, K, Opm::getValue(cold.L()));
    Opm::FlashStatistics::get().reset();
    BOOST_REQUIRE(!PtFlash::solve(warm, PTFlashMethod::SsiNewton, flashTolerance, 0));
    BOOST_CHECK_EQUAL(Opm::FlashStatistics::get().stabilityTests, 0);
    BOOST_CHECK_EQUAL(Opm::FlashStatistics::get().splitRetries, 0);
}

// The certificate is a proof: a "split" of a stable feed is never below it.
BOOST_AUTO_TEST_CASE(SplitOfAStableFeedIsNotBelowIt)
{
    auto cold = makeColdState(2.e5, 700.0);
    BOOST_REQUIRE(PtFlash::solve(cold, PTFlashMethod::SsiNewton, flashTolerance, 0));
    ScalarFluidState fs;
    fs.setPressure(FluidSystem::oilPhaseIdx, 2.e5);
    fs.setPressure(FluidSystem::gasPhaseIdx, 2.e5);
    // A hot vapour, single-phase by its stability test.
    fs.setTemperature(700.0);
    const ComponentVector z {feed[0], feed[1], feed[2]};
    const Scalar L = 0.4;
    // Two compositions on either side of the feed, with L x + (1 - L) y = z.
    const ComponentVector x {0.5, 0.15, 0.35};
    ComponentVector y;
    for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
        fs.setMoleFraction(compIdx, z[compIdx]);
        y[compIdx] = (z[compIdx] - L * x[compIdx]) / (1 - L);
        fs.setMoleFraction(FluidSystem::oilPhaseIdx, compIdx, x[compIdx]);
        fs.setMoleFraction(FluidSystem::gasPhaseIdx, compIdx, y[compIdx]);
    }
    typename FluidSystem::template ParameterCache<Scalar> cache(0);
    for (unsigned phaseIdx = 0; phaseIdx < 2; ++phaseIdx) {
        cache.updatePhase(fs, phaseIdx);
        for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
            fs.setFugacityCoefficient(phaseIdx, compIdx,
                                      FluidSystem::fugacityCoefficient(fs, cache, phaseIdx, compIdx));
        }
    }
    BOOST_CHECK(!ExposedPtFlash::splitIsBelowFeed_(fs, z, L, /*eosRegionIdx=*/0));
}

// Below 1e-10 the clamped liquid coefficient of the heavy component hides
// how far the split lies below the feed. The warm split, 0.02 RT below the
// feed by the unclamped equation of state, stays two-phase without a
// stability test.
BOOST_AUTO_TEST_CASE(WarmSplitBelowTheClampIsKept)
{
    {
        ScalarFluidState fs;
        for (unsigned phaseIdx = 0; phaseIdx < 2; ++phaseIdx) {
            fs.setPressure(phaseIdx, clampPressure);
            for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
                fs.setMoleFraction(phaseIdx, compIdx, feed[compIdx]);
            }
        }
        fs.setTemperature(clampTemperature);
        typename FluidSystem::template ParameterCache<Scalar> cache(0);
        cache.updatePhase(fs, FluidSystem::oilPhaseIdx);
        using CubicEOS = Opm::CubicEOS<Scalar, FluidSystem>;
        BOOST_REQUIRE_LT(
            CubicEOS::computeLogFugacityCoefficient(fs, cache, FluidSystem::oilPhaseIdx, 2),
            std::log(1e-10));
        BOOST_CHECK_EQUAL(
            CubicEOS::computeFugacityCoefficient(fs, cache, FluidSystem::oilPhaseIdx, 2), 1e-10);
        BOOST_CHECK_CLOSE(
            CubicEOS::computeFugacityCoefficient(fs, cache, FluidSystem::oilPhaseIdx, 0),
            std::exp(CubicEOS::computeLogFugacityCoefficient(fs, cache, FluidSystem::oilPhaseIdx, 0)),
            1e-12);
    }
    auto warm = makeState(clampPressure, clampTemperature, clampSeedK, clampSeedL);
    Opm::FlashStatistics::get().reset();
    BOOST_REQUIRE(!PtFlash::solve(warm, PTFlashMethod::SsiNewton, flashTolerance, 0));
    BOOST_CHECK_EQUAL(Opm::FlashStatistics::get().stabilityTests, 0);
    BOOST_CHECK_GT(Opm::getValue(warm.L()), 0.6);
    BOOST_CHECK_LT(Opm::getValue(warm.L()), 0.7);
}

// Found while measuring the warm start (master 0c495054a): with the heavy
// component's coefficient clamped at 1e-10, the stability test of a cold
// start calls this state single-phase, although the split of the warm start
// lies 0.02 RT below the feed (independent Peng-Robinson: a vapour-like trial
// grows to S - 1 = +0.11). Noted, not fixed here.
BOOST_AUTO_TEST_CASE(ColdStartFindsTheSplitBelowTheClamp, *boost::unit_test::expected_failures(1))
{
    auto cold = makeColdState(clampPressure, clampTemperature);
    const bool single_phase = PtFlash::solve(cold, PTFlashMethod::SsiNewton, flashTolerance, 0);
    BOOST_CHECK(!single_phase);
}

// Successive substitution stops just below the tolerance. A warm start next
// to its answer, whose first check passes, then returned that answer
// unchanged although the state had moved: the answer did not follow its own
// derivatives, which costs the caller's Newton iteration its quadratic
// convergence.
BOOST_AUTO_TEST_CASE(WarmStartNextToItsAnswerFollowsItsDerivatives)
{
    constexpr Scalar pressure = 60.e5;
    constexpr Scalar temperature = 300.0;
    const auto ratios = [](const FluidState& fs) {
        std::array<Scalar, numComponents> K;
        for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
            K[compIdx] = Opm::getValue(fs.K(compIdx));
        }
        return K;
    };
    auto cold = makeColdState(pressure, temperature);
    BOOST_REQUIRE(!PtFlash::solve(cold, PTFlashMethod::SsiNewton, flashTolerance, 0));
    // Two more iterations of a cell whose state has not changed: the second
    // passes its first check.
    auto previous = cold;
    for (int iteration = 0; iteration < 2; ++iteration) {
        auto again = makeState(pressure, temperature, ratios(previous),
                               Opm::getValue(previous.L()));
        BOOST_REQUIRE(!PtFlash::solve(again, PTFlashMethod::SsiNewton, flashTolerance, 0));
        previous = again;
    }
    // Changes small enough for the first check to pass again.
    for (const Scalar relativeChange : {1e-10, 1e-9}) {
        BOOST_TEST_CONTEXT("relative pressure change " << relativeChange)
        {
            const Scalar dp = pressure * relativeChange;
            auto next = makeState(pressure + dp, temperature, ratios(previous),
                                  Opm::getValue(previous.L()));
            BOOST_REQUIRE(!PtFlash::solve(next, PTFlashMethod::SsiNewton, flashTolerance, 0));
            const Scalar predicted = previous.L().derivative(0) * dp;
            const Scalar change = Opm::getValue(next.L()) - Opm::getValue(previous.L());
            BOOST_CHECK_SMALL(change - predicted, 1e-3 * std::abs(predicted));
        }
    }
}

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
