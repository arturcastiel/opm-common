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
 * \brief The Newton split with one automatic-differentiation evaluation per
 *        phase, in that phase's own mole fractions, against the Newton split
 *        with 2N + 1 automatic derivatives of both phases in all unknowns.
 *
 *        A phase depends on its own composition only, so the two give the
 *        same composition Jacobian and the same residual to the last bit, and
 *        Newton the same iterates. The reference Newton here is the loop of
 *        newtonComposition_() with every unknown an automatic-differentiation
 *        variable and the Jacobian of assembleNewton_(), with the parameter
 *        cache the flash takes at a constant pressure and temperature. Both
 *        must succeed or fail together and give the same split and the same
 *        Jacobian at the answer, bit for bit, for a three- and a
 *        six-component mixture, from Wilson's ratios and from perturbed
 *        splits.
 */
#include "config.h"

#define BOOST_TEST_MODULE PtFlashLeanNewton
#include <boost/test/unit_test.hpp>

#include <opm/material/constraintsolvers/PTFlash.hpp>
#include <opm/material/constraintsolvers/PTFlashMethod.hpp>
#include <opm/material/densead/Evaluation.hpp>
#include <opm/material/fluidstates/CompositionalFluidState.hpp>
#include <opm/material/fluidsystems/GenericOilGasWaterFluidSystem.hpp>

#include <opm/common/Exceptions.hpp>

#include <dune/common/fmatrix.hh>
#include <dune/common/fvector.hh>

#include <array>
#include <cmath>
#include <optional>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace {

using Scalar = double;
using PTFlashMethod = Opm::PTFlashMethod;
constexpr unsigned eosRegionIdx = 0;
constexpr Scalar flashTolerance = 1e-8;

using ThreeComponentFluid = Opm::GenericOilGasWaterFluidSystem<Scalar, 3, false>;
using SixComponentFluid = Opm::GenericOilGasWaterFluidSystem<Scalar, 6, false>;

template <class FluidSystem>
class ExposedPtFlash : public Opm::PTFlash<Scalar, FluidSystem>
{
    using Base = Opm::PTFlash<Scalar, FluidSystem>;

public:
    using Base::assembleNewton_;
    using Base::computeLiquidVapor_;
    using Base::newtonComposition_;
    using Base::newtonResidual_;
    using Base::parameterCacheType_;
    using Base::phaseCompositionJacobian_;
    using Base::phaseCompositionsArePhysical_;
    using Base::phasesCoincide_;
    using typename Base::PhaseCoefficients;
};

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

template <class FluidSystem>
using ScalarState = Opm::CompositionalFluidState<Scalar, FluidSystem>;
template <class FluidSystem>
using ComponentVector = Dune::FieldVector<Scalar, FluidSystem::numComponents>;
template <class FluidSystem>
using FlashMatrix = Dune::FieldMatrix<Scalar,
                                      2 * FluidSystem::numComponents + 1,
                                      2 * FluidSystem::numComponents + 1>;

// The outcome of a Newton solve: the split and the Jacobian at the answer.
template <class FluidSystem>
struct Outcome
{
    bool solved = false;
    ScalarState<FluidSystem> state;
    ComponentVector<FluidSystem> K;
    Scalar L = 0.0;
    FlashMatrix<FluidSystem> jacobian;
};

// The flash unknowns as automatic-differentiation variables, each phase
// evaluated with 2N + 1 derivatives, as newtonComposition_() did before it
// evaluated each phase in its own mole fractions only; the parameter cache is
// the flash's at a constant pressure and temperature.
template <class FluidSystem>
struct AutomaticNewton
{
    static constexpr int numComponents = FluidSystem::numComponents;
    static constexpr int numUnknowns = 2 * numComponents + 1;
    using Eval = Opm::DenseAd::Evaluation<Scalar, numUnknowns>;
    using EvalState = Opm::CompositionalFluidState<Eval, FluidSystem>;
    static constexpr auto oilPhaseIdx = FluidSystem::oilPhaseIdx;
    static constexpr auto gasPhaseIdx = FluidSystem::gasPhaseIdx;

    std::vector<Eval> x = std::vector<Eval>(numComponents);
    std::vector<Eval> y = std::vector<Eval>(numComponents);
    Eval liquidFraction;
    EvalState state;
    using Cache = typename decltype(ExposedPtFlash<FluidSystem>::template
                                        parameterCacheType_<Eval, true>())::type;
    Cache cache{eosRegionIdx};

    explicit AutomaticNewton(const ScalarState<FluidSystem>& fs)
    {
        for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
            x[compIdx] = Eval(fs.moleFraction(oilPhaseIdx, compIdx), compIdx);
            y[compIdx] = Eval(fs.moleFraction(gasPhaseIdx, compIdx), numComponents + compIdx);
        }
        liquidFraction = Eval(fs.L(), numUnknowns - 1);
        state.setPressure(oilPhaseIdx, fs.pressure(oilPhaseIdx));
        state.setPressure(gasPhaseIdx, fs.pressure(gasPhaseIdx));
        state.setTemperature(fs.temperature(0));
    }

    void evaluate()
    {
        for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
            state.setMoleFraction(oilPhaseIdx, compIdx, x[compIdx]);
            state.setMoleFraction(gasPhaseIdx, compIdx, y[compIdx]);
            state.setKvalue(compIdx, y[compIdx] / x[compIdx]);
        }
        state.setLvalue(liquidFraction);
        for (const auto phaseIdx : {oilPhaseIdx, gasPhaseIdx}) {
            cache.updatePhase(state, phaseIdx);
            for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
                state.setFugacityCoefficient(
                    phaseIdx, compIdx,
                    FluidSystem::fugacityCoefficient(state, cache, phaseIdx, compIdx));
            }
        }
    }

    void assemble(const ComponentVector<FluidSystem>& z,
                  FlashMatrix<FluidSystem>& jacobian,
                  Dune::FieldVector<Scalar, numUnknowns>& residual) const
    {
        ExposedPtFlash<FluidSystem>::template assembleNewton_<EvalState,
                                                              ComponentVector<FluidSystem>,
                                                              numUnknowns,
                                                              numUnknowns>(state, z, jacobian,
                                                                           residual);
    }
};

// The Newton loop of newtonComposition_() with the Jacobian of
// assembleNewton_() from 2N + 1 automatic derivatives.
template <class FluidSystem>
Outcome<FluidSystem> referenceNewton(ComponentVector<FluidSystem> K,
                                     Scalar L,
                                     ScalarState<FluidSystem> fs,
                                     const ComponentVector<FluidSystem>& z)
{
    using Automatic = AutomaticNewton<FluidSystem>;
    constexpr int numComponents = FluidSystem::numComponents;
    constexpr int numUnknowns = Automatic::numUnknowns;

    Outcome<FluidSystem> outcome;
    ExposedPtFlash<FluidSystem>::computeLiquidVapor_(fs, L, K, z);
    fs.setLvalue(L);
    if (ExposedPtFlash<FluidSystem>::phasesCoincide_(fs)) {
        return outcome;
    }
    Automatic newton(fs);
    Dune::FieldVector<Scalar, numUnknowns> residual;
    Dune::FieldVector<Scalar, numUnknowns> step;
    try {
        newton.evaluate();
        for (int iteration = 0; iteration < 1000; ++iteration) {
            newton.assemble(z, outcome.jacobian, residual);
            if (residual.two_norm() < flashTolerance) {
                outcome.solved = true;
                break;
            }
            outcome.jacobian.solve(step, residual);
            for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
                newton.x[compIdx] -= step[compIdx];
                newton.y[compIdx] -= step[numComponents + compIdx];
            }
            newton.liquidFraction -= step[numUnknowns - 1];
            newton.evaluate();
        }
    } catch (const Opm::NumericalProblem&) {
        return outcome;
    } catch (const Dune::FMatrixError&) {
        return outcome;
    }
    for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
        const Scalar liquid = newton.x[compIdx].value();
        const Scalar vapour = newton.y[compIdx].value();
        fs.setMoleFraction(FluidSystem::oilPhaseIdx, compIdx, liquid);
        fs.setMoleFraction(FluidSystem::gasPhaseIdx, compIdx, vapour);
        if (liquid > 0) {
            K[compIdx] = newton.state.K(compIdx).value();
        }
    }
    fs.setLvalue(newton.liquidFraction.value());
    // The bounds newtonComposition_() requires of an answer.
    outcome.solved = outcome.solved && std::isfinite(fs.L())
        && ExposedPtFlash<FluidSystem>::phaseCompositionsArePhysical_(fs);
    outcome.L = newton.liquidFraction.value();
    outcome.K = K;
    outcome.state = fs;
    return outcome;
}

template <class FluidSystem>
Outcome<FluidSystem> leanNewton(ComponentVector<FluidSystem> K,
                                Scalar L,
                                ScalarState<FluidSystem> fs,
                                const ComponentVector<FluidSystem>& z)
{
    Outcome<FluidSystem> outcome;
    try {
        outcome.jacobian = ExposedPtFlash<FluidSystem>::newtonComposition_(
                               K, L, fs, z, flashTolerance, eosRegionIdx, 0)
                               .jacobian;
        outcome.solved = true;
    } catch (const Opm::NumericalProblem&) {
        return outcome;
    } catch (const Dune::FMatrixError&) {
        return outcome;
    }
    outcome.K = K;
    outcome.L = L;
    outcome.state = fs;
    return outcome;
}

// A scalar state at (p, T, z) with Wilson's ratios.
template <class FluidSystem>
ScalarState<FluidSystem>
makeState(const Scalar pressure, const Scalar temperature, const ComponentVector<FluidSystem>& z)
{
    ScalarState<FluidSystem> fs;
    fs.setPressure(FluidSystem::oilPhaseIdx, pressure);
    fs.setPressure(FluidSystem::gasPhaseIdx, pressure);
    fs.setTemperature(temperature);
    for (int compIdx = 0; compIdx < FluidSystem::numComponents; ++compIdx) {
        fs.setMoleFraction(compIdx, z[compIdx]);
        fs.setKvalue(compIdx, fs.wilsonK_(compIdx, eosRegionIdx));
    }
    fs.setLvalue(-1.0);
    return fs;
}

// One Newton step's assembly at a state that is not an answer: the
// composition Jacobian and the fugacity coefficients of the per-phase
// evaluation, and the residual on values, against those of 2N + 1 automatic
// derivatives, to the last bit.
template <class FluidSystem>
void checkAssembly(const ScalarState<FluidSystem>& fs, const ComponentVector<FluidSystem>& z)
{
    using Flash = ExposedPtFlash<FluidSystem>;
    using Automatic = AutomaticNewton<FluidSystem>;
    constexpr int numComponents = FluidSystem::numComponents;
    constexpr int numUnknowns = Automatic::numUnknowns;

    Automatic automatic(fs);
    automatic.evaluate();
    FlashMatrix<FluidSystem> automaticJacobian;
    Dune::FieldVector<Scalar, numUnknowns> automaticResidual;
    automatic.assemble(z, automaticJacobian, automaticResidual);

    typename Flash::PhaseCoefficients coefficients;
    const auto jacobian = Flash::phaseCompositionJacobian_(fs, eosRegionIdx, &coefficients);
    auto lean = fs;
    for (const auto phaseIdx : {FluidSystem::oilPhaseIdx, FluidSystem::gasPhaseIdx}) {
        for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
            BOOST_CHECK_EQUAL(coefficients[phaseIdx][compIdx],
                              automatic.state.fugacityCoefficient(phaseIdx, compIdx).value());
            lean.setFugacityCoefficient(phaseIdx, compIdx, coefficients[phaseIdx][compIdx]);
        }
    }
    Dune::FieldVector<Scalar, numUnknowns> residual;
    Flash::newtonResidual_(lean, z, residual);
    for (int row = 0; row < numUnknowns; ++row) {
        BOOST_CHECK_EQUAL(residual[row], automaticResidual[row]);
        for (int col = 0; col < numUnknowns; ++col) {
            BOOST_CHECK_EQUAL(jacobian[row][col], automaticJacobian[row][col]);
        }
    }
}

template <class FluidSystem>
void compareNewtons(const std::vector<std::vector<Scalar>>& compositions,
                    const std::vector<Scalar>& pressures,
                    const Scalar temperature)
{
    constexpr int numComponents = FluidSystem::numComponents;
    int solved = 0;
    int failed = 0;
    for (const auto& composition : compositions) {
        ComponentVector<FluidSystem> z;
        for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
            z[compIdx] = composition[compIdx];
        }
        for (const Scalar pressure : pressures) {
            BOOST_TEST_CONTEXT(numComponents << " components, p = " << pressure / 1e5
                               << " bar, z[0] = " << z[0]) {
                const auto fs = makeState<FluidSystem>(pressure, temperature, z);
                // Starting points: Wilson's ratios with an even split, and
                // the split of substitution, perturbed.
                std::vector<std::pair<ComponentVector<FluidSystem>, Scalar>> starts;
                ComponentVector<FluidSystem> wilson;
                for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
                    wilson[compIdx] = fs.K(compIdx);
                }
                starts.emplace_back(wilson, 0.5);
                auto ssi = fs;
                bool singlePhase = true;
                try {
                    singlePhase = Opm::PTFlash<Scalar, FluidSystem>::flash_solve_scalar(
                        ssi, PTFlashMethod::Ssi, flashTolerance, eosRegionIdx);
                } catch (const Opm::NumericalProblem&) {
                }
                if (!singlePhase) {
                    for (const Scalar factor : {0.97, 1.05}) {
                        ComponentVector<FluidSystem> K;
                        for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
                            K[compIdx] = ssi.K(compIdx) * (compIdx % 2 == 0 ? factor : 1 / factor);
                        }
                        starts.emplace_back(K, ssi.L());
                    }
                }
                for (const auto& [K, L] : starts) {
                    auto start = fs;
                    auto startL = L;
                    auto startK = K;
                    ExposedPtFlash<FluidSystem>::computeLiquidVapor_(start, startL, startK, z);
                    start.setLvalue(L);
                    checkAssembly<FluidSystem>(start, z);

                    const auto reference = referenceNewton<FluidSystem>(K, L, fs, z);
                    const auto lean = leanNewton<FluidSystem>(K, L, fs, z);
                    BOOST_CHECK_EQUAL(lean.solved, reference.solved);
                    if (!lean.solved || !reference.solved) {
                        ++failed;
                        continue;
                    }
                    ++solved;
                    BOOST_CHECK_EQUAL(lean.L, reference.L);
                    for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
                        BOOST_CHECK_EQUAL(lean.K[compIdx], reference.K[compIdx]);
                        for (const auto phaseIdx : {FluidSystem::oilPhaseIdx, FluidSystem::gasPhaseIdx}) {
                            BOOST_CHECK_EQUAL(lean.state.moleFraction(phaseIdx, compIdx),
                                              reference.state.moleFraction(phaseIdx, compIdx));
                        }
                    }
                    for (int row = 0; row < 2 * numComponents + 1; ++row) {
                        for (int col = 0; col < 2 * numComponents + 1; ++col) {
                            BOOST_CHECK_EQUAL(lean.jacobian[row][col], reference.jacobian[row][col]);
                        }
                    }
                }
            }
        }
    }
    BOOST_TEST_MESSAGE(numComponents << " components: " << solved
                       << " Newton solves identical to the bit, " << failed
                       << " failed by both");
    BOOST_CHECK(solved > 20);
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
