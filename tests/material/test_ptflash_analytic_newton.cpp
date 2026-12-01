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
 * \brief The Newton split on values, with the Jacobian from the analytic
 *        composition derivatives of ln phi, against the Newton split with
 *        automatic differentiation.
 *
 *        The same fluid system without the analytic derivatives makes the
 *        flash iterate Newton with automatic differentiation. Both Newton
 *        solves in (x, y, L), from the same previous split, must succeed or
 *        fail together and find the same split to round-off. Both flashes,
 *        cold and from the previous split, by Newton alone and by
 *        substitution followed by Newton, must succeed or fail on the same
 *        states and find the same phase state and split to the flash
 *        tolerance: with the analytic derivatives an interior split takes the
 *        Gibbs-energy Newton in the vapour mole numbers instead. For a three-
 *        and a six-component mixture.
 */
#include "config.h"

#define BOOST_TEST_MODULE PtFlashAnalyticNewton
#include <boost/test/unit_test.hpp>

#include <opm/material/constraintsolvers/PTFlash.hpp>
#include <opm/material/constraintsolvers/PTFlashMethod.hpp>
#include <opm/material/fluidstates/CompositionalFluidState.hpp>
#include <opm/material/fluidsystems/GenericOilGasWaterFluidSystem.hpp>

#include <opm/common/Exceptions.hpp>

#include <dune/common/fmatrix.hh>

#include <algorithm>
#include <array>
#include <cmath>
#include <optional>
#include <string>
#include <tuple>
#include <vector>

namespace {

using Scalar = double;
using PTFlashMethod = Opm::PTFlashMethod;
constexpr unsigned eosRegionIdx = 0;
constexpr Scalar flashTolerance = 1e-8;
// Largest difference of x, y and L between the two Newton solves in (x, y, L).
constexpr Scalar splitTolerance = 1e-10;
// Largest difference of x, y and L between the two flashes, which may end in
// different Newton methods, each at the flash tolerance.
constexpr Scalar flashSplitTolerance = 1e-6;

using ThreeComponentFluid = Opm::GenericOilGasWaterFluidSystem<Scalar, 3, false>;
using SixComponentFluid = Opm::GenericOilGasWaterFluidSystem<Scalar, 6, false>;

// The same fluid system without the analytic derivatives of ln phi.
template <class FluidSystem>
struct AutomaticFluidSystem : public FluidSystem
{
    template <class... Args>
    static void fugacityCoefficientsAndDerivatives(Args&&...) = delete;
};

template <class FluidSystem>
class ExposedPtFlash : public Opm::PTFlash<Scalar, FluidSystem>
{
    using Base = Opm::PTFlash<Scalar, FluidSystem>;

public:
    using Base::hasAnalyticFugacityDerivatives_;
    using Base::newtonComposition_;
};

static_assert(ExposedPtFlash<ThreeComponentFluid>::hasAnalyticFugacityDerivatives_);
static_assert(ExposedPtFlash<SixComponentFluid>::hasAnalyticFugacityDerivatives_);
static_assert(!ExposedPtFlash<AutomaticFluidSystem<ThreeComponentFluid>>::hasAnalyticFugacityDerivatives_);
static_assert(!ExposedPtFlash<AutomaticFluidSystem<SixComponentFluid>>::hasAnalyticFugacityDerivatives_);

struct Component
{
    std::string name;
    Scalar molarMass, criticalTemperature, criticalPressure, criticalVolume, acentricFactor;
};

template <class FluidSystem>
void defineFluid(const std::vector<Component>& components,
                 const std::vector<std::tuple<int, int, Scalar>>& interactions)
{
    FluidSystem::init();
    for (const auto& c : components) {
        FluidSystem::addComponent(typename FluidSystem::ComponentParam{
            c.name, c.molarMass, c.criticalTemperature, c.criticalPressure, c.criticalVolume,
            c.acentricFactor});
    }
    // The lower triangle, row by row.
    std::vector<Scalar> coefficients;
    for (int row = 1; row < FluidSystem::numComponents; ++row) {
        for (int col = 0; col < row; ++col) {
            Scalar value = 0.0;
            for (const auto& [i, j, k] : interactions) {
                if ((i == row && j == col) || (i == col && j == row)) {
                    value = k;
                }
            }
            coefficients.push_back(value);
        }
    }
    FluidSystem::setInteractionCoefficients(std::move(coefficients));
}

// CO2, methane and decane; and the six SPE5 pseudo-components.
struct Fixture
{
    Fixture()
    {
        defineFluid<ThreeComponentFluid>({{"CO2", 44.01, 304.128, 73.773e5, 0.09412, 0.22394},
                                          {"C1", 16.04, 190.564, 45.992e5, 0.09863, 0.01142},
                                          {"C10", 142.28, 617.7, 21.03e5, 0.6098, 0.4884}},
                                         {{0, 1, 0.1}, {0, 2, 0.1}, {1, 2, 0.0411}});
        defineFluid<SixComponentFluid>({{"S1", 16.04, 190.56, 4.6043e6, 0.0998, 0.013},
                                        {"S3", 44.10, 369.83, 4.2493e6, 0.2005, 0.1524},
                                        {"S6", 86.18, 507.44, 3.0123e6, 0.3698, 0.3007},
                                        {"S10", 142.29, 617.67, 2.0960e6, 0.6297, 0.4885},
                                        {"S15", 206.00, 705.56, 1.3790e6, 1.0423, 0.6500},
                                        {"S20", 282.00, 766.67, 1.1170e6, 1.3412, 0.8500}},
                                       {{0, 4, 0.05}, {0, 5, 0.05}, {1, 4, 0.005}, {1, 5, 0.005}});
    }
};

template <int numComponents>
struct Split
{
    bool solved = false;
    bool singlePhase = true;
    Scalar L = 0.0;
    std::array<Scalar, numComponents> x{}, y{}, K{};
};

// A scalar state at (p, T, z), from Wilson's ratios without a split, or from
// a previous split.
template <class FluidSystem>
Opm::CompositionalFluidState<Scalar, FluidSystem>
makeState(const Scalar pressure,
          const Scalar temperature,
          const std::vector<Scalar>& z,
          const Split<FluidSystem::numComponents>* previous)
{
    Opm::CompositionalFluidState<Scalar, FluidSystem> fs;
    fs.setPressure(FluidSystem::oilPhaseIdx, pressure);
    fs.setPressure(FluidSystem::gasPhaseIdx, pressure);
    fs.setTemperature(temperature);
    for (int compIdx = 0; compIdx < FluidSystem::numComponents; ++compIdx) {
        fs.setMoleFraction(compIdx, z[compIdx]);
        fs.setKvalue(compIdx, previous ? previous->K[compIdx] : fs.wilsonK_(compIdx, eosRegionIdx));
    }
    fs.setLvalue(previous ? previous->L : -1.0);
    return fs;
}

template <class Flash, class FluidSystem>
Split<FluidSystem::numComponents> flash(Opm::CompositionalFluidState<Scalar, FluidSystem> fs,
                                        const PTFlashMethod method)
{
    Split<FluidSystem::numComponents> split;
    try {
        split.singlePhase = Flash::flash_solve_scalar(fs, method, flashTolerance, eosRegionIdx);
        split.solved = true;
    } catch (const Opm::NumericalProblem&) {
        return split;
    } catch (const Dune::FMatrixError&) {
        return split;
    }
    split.L = fs.L();
    for (int compIdx = 0; compIdx < FluidSystem::numComponents; ++compIdx) {
        split.x[compIdx] = fs.moleFraction(FluidSystem::oilPhaseIdx, compIdx);
        split.y[compIdx] = fs.moleFraction(FluidSystem::gasPhaseIdx, compIdx);
        split.K[compIdx] = fs.K(compIdx);
    }
    return split;
}

// Newton in (x, y, L) alone, from the state's ratios and liquid fraction.
template <class Flash, class FluidSystem>
Split<FluidSystem::numComponents> newton(Opm::CompositionalFluidState<Scalar, FluidSystem> fs)
{
    constexpr int numComponents = FluidSystem::numComponents;
    Split<numComponents> split;
    Dune::FieldVector<Scalar, numComponents> K, z;
    for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
        K[compIdx] = fs.K(compIdx);
        z[compIdx] = fs.moleFraction(compIdx);
    }
    Scalar L = fs.L();
    try {
        Flash::newtonComposition_(K, L, fs, z, flashTolerance, eosRegionIdx, /*verbosity=*/0,
                                  /*gibbs=*/false);
        split.solved = true;
    } catch (const Opm::NumericalProblem&) {
        return split;
    } catch (const Dune::FMatrixError&) {
        return split;
    }
    split.singlePhase = false;
    split.L = L;
    for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
        split.x[compIdx] = fs.moleFraction(FluidSystem::oilPhaseIdx, compIdx);
        split.y[compIdx] = fs.moleFraction(FluidSystem::gasPhaseIdx, compIdx);
        split.K[compIdx] = K[compIdx];
    }
    return split;
}

template <int numComponents>
Scalar splitDifference(const Split<numComponents>& a, const Split<numComponents>& b)
{
    Scalar difference = std::abs(a.L - b.L);
    for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
        difference = std::max({difference, std::abs(a.x[compIdx] - b.x[compIdx]),
                               std::abs(a.y[compIdx] - b.y[compIdx])});
    }
    return difference;
}

template <class FluidSystem>
void compareNewtons(const std::vector<std::vector<Scalar>>& compositions,
                    const std::vector<Scalar>& pressures,
                    const Scalar temperature)
{
    using Analytic = Opm::PTFlash<Scalar, FluidSystem>;
    using Automatic = Opm::PTFlash<Scalar, AutomaticFluidSystem<FluidSystem>>;
    constexpr int numComponents = FluidSystem::numComponents;
    int newtonSplits = 0;
    Scalar newtonLargest = 0.0;
    for (const auto method : {PTFlashMethod::Newton, PTFlashMethod::SsiNewton}) {
        int twoPhase = 0;
        int failed = 0;
        Scalar largest = 0.0;
        for (const auto& z : compositions) {
            for (const Scalar pressure : pressures) {
                BOOST_TEST_CONTEXT(numComponents << " components, "
                                   << Opm::ptFlashMethodToString(method) << ", p = "
                                   << pressure / 1e5 << " bar, z[0] = " << z[0]) {
                    const auto coldState = makeState<FluidSystem>(pressure, temperature, z, nullptr);
                    const auto cold = flash<Analytic>(coldState, method);
                    std::vector<std::pair<Split<numComponents>, Split<numComponents>>> results{
                        {cold, flash<Automatic>(coldState, method)}};
                    if (cold.solved && !cold.singlePhase) {
                        // The next state from this split, as a warm start.
                        const auto warmState
                            = makeState<FluidSystem>(pressure + 3.0e5, temperature, z, &cold);
                        results.emplace_back(flash<Analytic>(warmState, method),
                                             flash<Automatic>(warmState, method));
                        if (method == PTFlashMethod::Newton) {
                            const auto analytic
                                = newton<ExposedPtFlash<FluidSystem>>(warmState);
                            const auto automatic
                                = newton<ExposedPtFlash<AutomaticFluidSystem<FluidSystem>>>(warmState);
                            BOOST_CHECK_EQUAL(analytic.solved, automatic.solved);
                            if (analytic.solved && automatic.solved) {
                                ++newtonSplits;
                                const Scalar difference = splitDifference(analytic, automatic);
                                BOOST_CHECK_LE(difference, splitTolerance);
                                newtonLargest = std::max(newtonLargest, difference);
                            }
                        }
                    }
                    for (const auto& [analytic, automatic] : results) {
                        BOOST_CHECK_EQUAL(analytic.solved, automatic.solved);
                        if (!analytic.solved || !automatic.solved) {
                            ++failed;
                            continue;
                        }
                        BOOST_CHECK_EQUAL(analytic.singlePhase, automatic.singlePhase);
                        if (analytic.singlePhase || automatic.singlePhase) {
                            continue;
                        }
                        ++twoPhase;
                        const Scalar difference = splitDifference(analytic, automatic);
                        BOOST_CHECK_LE(difference, flashSplitTolerance);
                        largest = std::max(largest, difference);
                    }
                }
            }
        }
        BOOST_TEST_MESSAGE(numComponents << " components, " << Opm::ptFlashMethodToString(method)
                           << ": " << twoPhase << " two-phase splits, " << failed
                           << " failed by both, largest difference " << largest);
        BOOST_CHECK(twoPhase > 0);
    }
    BOOST_TEST_MESSAGE(numComponents << " components, Newton in (x, y, L): " << newtonSplits
                       << " splits, largest difference " << newtonLargest);
    BOOST_CHECK(newtonSplits > 0);
}

} // anonymous namespace

BOOST_GLOBAL_FIXTURE(Fixture);

BOOST_AUTO_TEST_CASE(ThreeComponents)
{
    compareNewtons<ThreeComponentFluid>({{0.1, 0.8, 0.1}, {0.3, 0.5, 0.2}, {0.6, 0.2, 0.2},
                                         {0.2, 0.4, 0.4}, {0.05, 0.45, 0.5}},
                                        {20.0e5, 40.0e5, 60.0e5, 80.0e5, 100.0e5, 120.0e5,
                                         140.0e5, 160.0e5},
                                        423.15);
}

BOOST_AUTO_TEST_CASE(SixComponents)
{
    compareNewtons<SixComponentFluid>({{0.5, 0.03, 0.07, 0.2, 0.15, 0.05},
                                       {0.77, 0.2, 0.01, 0.01, 0.005, 0.005},
                                       {0.35, 0.1, 0.15, 0.2, 0.12, 0.08}},
                                      {20.0e5, 50.0e5, 80.0e5, 110.0e5, 140.0e5, 170.0e5,
                                       200.0e5, 250.0e5},
                                      344.26);
}
