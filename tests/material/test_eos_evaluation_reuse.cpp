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
 *
 * \brief The equation of state evaluated once where its inputs repeat gives
 *        the values of evaluating it again, to the last bit.
 */
#include "config.h"

#define BOOST_TEST_MODULE EosEvaluationReuse
#include <boost/test/unit_test.hpp>

#include <opm/material/common/PolynomialUtils.hpp>
#include <opm/material/constraintsolvers/PTFlash.hpp>
#include <opm/material/densead/Evaluation.hpp>
#include <opm/material/eos/CubicEOS.hpp>
#include <opm/material/eos/CubicEOSParams.hpp>
#include <opm/material/fluidstates/CompositionalFluidState.hpp>
#include <opm/material/fluidsystems/GenericOilGasWaterFluidSystem.hpp>

#include <opm/input/eclipse/EclipseState/Compositional/CompositionalConfig.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstring>
#include <random>
#include <vector>

namespace
{

using Scalar = double;
constexpr int numComponents = 3;
using FluidSystem = Opm::GenericOilGasWaterFluidSystem<Scalar, numComponents, false>;
using EOSType = Opm::CompositionalConfig::EOSType;
using Eval = Opm::DenseAd::Evaluation<Scalar, 4>;

constexpr std::array eosTypes {EOSType::PR, EOSType::PRCORR, EOSType::SRK, EOSType::RK};

struct State {
    Scalar pressure;
    Scalar temperature;
    std::array<Scalar, numComponents> composition;
};

// Liquid-like, vapour-like and near-critical states of CO2, C1 and C10.
const std::array states {
    State {60e5, 300.0, {0.10, 0.20, 0.70}},
    State {150e5, 380.0, {0.40, 0.50, 0.10}},
    State {250e5, 450.0, {0.30, 0.30, 0.40}},
    State {20e5, 520.0, {0.05, 0.90, 0.05}},
};

// The fluid system with a volume shift on two components and none on the
// third, so that both branches of the translation factor are exercised.
void initFluidSystem(const EOSType eos)
{
    FluidSystem::init();
    using Param = FluidSystem::ComponentParam;
    FluidSystem::addComponent(Param {"CO2", 44.01e-3, 304.1, 7.38e6, 0.094, 0.225, -0.05});
    FluidSystem::addComponent(Param {"C1", 16.04e-3, 190.6, 4.60e6, 0.099, 0.011, 0.0});
    FluidSystem::addComponent(Param {"C10", 142.3e-3, 617.7, 2.11e6, 0.603, 0.488, 0.08});
    FluidSystem::setInteractionCoefficients({0.1, 0.1, 0.0411});
    FluidSystem::setEosType(eos);
}

template <class Value>
Opm::CompositionalFluidState<Value, FluidSystem> fluidState(const State& state)
{
    Opm::CompositionalFluidState<Value, FluidSystem> fs;
    Value p = state.pressure;
    if constexpr (!std::is_floating_point_v<Value>) {
        p = Value::createVariable(state.pressure, 0);
    }
    fs.setPressure(FluidSystem::oilPhaseIdx, p);
    fs.setPressure(FluidSystem::gasPhaseIdx, p);
    fs.setTemperature(Value(state.temperature));
    for (int c = 0; c < numComponents; ++c) {
        Value x = state.composition[c];
        // Pressure and the first two mole fractions carry derivatives; the
        // last derivative is left for the temperature.
        if constexpr (!std::is_floating_point_v<Value>) {
            if (c + 2 < Value::numVars) {
                x = Value::createVariable(state.composition[c], c + 1);
            }
        }
        fs.setMoleFraction(FluidSystem::oilPhaseIdx, c, x);
        fs.setMoleFraction(FluidSystem::gasPhaseIdx, c, x);
        fs.setMoleFraction(c, x);
    }
    return fs;
}

bool sameBits(const Scalar a, const Scalar b)
{
    return std::memcmp(&a, &b, sizeof a) == 0;
}

template <class Value>
bool sameBits(const Value& a, const Value& b)
{
    if constexpr (std::is_floating_point_v<Value>) {
        return sameBits(static_cast<Scalar>(a), static_cast<Scalar>(b));
    } else {
        if (!sameBits(a.value(), b.value())) {
            return false;
        }
        for (int i = 0; i < Value::numVars; ++i) {
            // Signed zeros of derivatives are not compared.
            if (!(a.derivative(i) == b.derivative(i))) {
                return false;
            }
        }
        return true;
    }
}

template <class Value, unsigned phaseIdx>
bool samePure(const Opm::CubicEOSParams<Value, FluidSystem, phaseIdx>& a,
              const Opm::CubicEOSParams<Value, FluidSystem, phaseIdx>& b)
{
    for (unsigned i = 0; i < numComponents; ++i) {
        if (!sameBits(a.Ai(i), b.Ai(i)) || !sameBits(a.Bi(i), b.Bi(i))
            || !sameBits(a.volumeTranslationFactor(i), b.volumeTranslationFactor(i))) {
            return false;
        }
        for (unsigned j = 0; j < numComponents; ++j) {
            if (!sameBits(a.aCache(i, j), b.aCache(i, j))) {
                return false;
            }
        }
    }
    return true;
}

template <class Value>
void checkPureParameters()
{
    using Params = Opm::CubicEOSParams<Value, FluidSystem, FluidSystem::oilPhaseIdx>;
    for (const auto eos : eosTypes) {
        initFluidSystem(eos);
        Params reused;
        reused.setEOSType(eos);
        // Each state twice in a row, then the first one again.
        std::vector<State> sequence;
        for (const auto& s : states) {
            sequence.push_back(s);
            sequence.push_back(s);
        }
        sequence.push_back(states.front());
        for (const auto& s : sequence) {
            const auto fs = fluidState<Value>(s);
            reused.updatePure(fs.temperature(0), fs.pressure(0));
            Params fresh;
            fresh.setEOSType(eos);
            fresh.updatePure(fs.temperature(0), fs.pressure(0));
            BOOST_CHECK_MESSAGE(samePure(reused, fresh),
                                "kept pure parameters differ, EOS " << static_cast<int>(eos)
                                                                     << ", p " << s.pressure);
        }
        // A change of the equation of state at the same state recomputes them.
        const auto fs = fluidState<Value>(states.front());
        const EOSType other = eos == EOSType::SRK ? EOSType::PR : EOSType::SRK;
        reused.setEOSType(other);
        reused.updatePure(fs.temperature(0), fs.pressure(0));
        Params fresh;
        fresh.setEOSType(other);
        fresh.updatePure(fs.temperature(0), fs.pressure(0));
        BOOST_CHECK(samePure(reused, fresh));
    }
}

} // namespace

BOOST_AUTO_TEST_CASE(PureParametersKeptAtSameTemperatureAndPressure)
{
    checkPureParameters<Scalar>();
    checkPureParameters<Eval>();
}

BOOST_AUTO_TEST_CASE(PureParametersSharedBetweenPhases)
{
    // A cache that updates the oil phase first gives the gas phase those pure
    // parameters; they must be those of a cache that updates the gas alone.
    for (const auto eos : eosTypes) {
        initFluidSystem(eos);
        for (const auto& s : states) {
            const auto fs = fluidState<Eval>(s);
            FluidSystem::ParameterCache<Eval> shared(0);
            shared.updatePhase(fs, FluidSystem::oilPhaseIdx);
            shared.updatePhase(fs, FluidSystem::gasPhaseIdx);
            FluidSystem::ParameterCache<Eval> alone(0);
            alone.updatePhase(fs, FluidSystem::gasPhaseIdx);
            BOOST_CHECK(samePure(shared.gasPhaseParams(), alone.gasPhaseParams()));
            BOOST_CHECK(sameBits(shared.molarVolume(FluidSystem::gasPhaseIdx),
                                 alone.molarVolume(FluidSystem::gasPhaseIdx)));
            BOOST_CHECK(sameBits(shared.phaseVolumeShift(FluidSystem::gasPhaseIdx),
                                 alone.phaseVolumeShift(FluidSystem::gasPhaseIdx)));
        }
    }
}

namespace
{

template <class Value>
void checkFugacityCoefficients()
{
    for (const auto eos : eosTypes) {
        initFluidSystem(eos);
        for (const auto& s : states) {
            const auto fs = fluidState<Value>(s);
            for (const unsigned phaseIdx : {FluidSystem::oilPhaseIdx, FluidSystem::gasPhaseIdx}) {
                FluidSystem::ParameterCache<Value> cache(0);
                cache.updatePhase(fs, phaseIdx);
                std::array<Value, numComponents> together;
                FluidSystem::fugacityCoefficients(fs, cache, phaseIdx, together);
                std::array<Value, numComponents> eosTogether;
                FluidSystem::CubicEOS::computeFugacityCoefficients(fs, cache, phaseIdx,
                                                                   eosTogether);
                for (unsigned c = 0; c < numComponents; ++c) {
                    const Value one = FluidSystem::fugacityCoefficient(fs, cache, phaseIdx, c);
                    BOOST_CHECK_MESSAGE(sameBits(together[c], one),
                                        "EOS " << static_cast<int>(eos) << ", phase " << phaseIdx
                                               << ", component " << c);
                    const Value eosOne = FluidSystem::CubicEOS::computeFugacityCoefficient(
                        fs, cache, phaseIdx, c);
                    BOOST_CHECK(sameBits(eosTogether[c], eosOne));
                    // The translation applies: the shifted components differ.
                    if (FluidSystem::volumeShift(c, 0) != 0.0) {
                        BOOST_CHECK(Opm::getValue(one) != Opm::getValue(eosOne));
                    }
                }
            }
        }
    }
}

} // namespace

BOOST_AUTO_TEST_CASE(FugacityCoefficientsTogetherEqualOneAtATime)
{
    checkFugacityCoefficients<Scalar>();
    checkFugacityCoefficients<Eval>();
}

namespace
{

// cubicExtremeRoot() must give the root cubicRoots() sorts to the same end.
template <class Value>
int extremeRootMismatches(const Value& a, const Value& b, const Value& c, const Value& d)
{
    int mismatches = 0;
    Value all[3] = {0.0, 0.0, 0.0};
    const unsigned numAll = Opm::cubicRoots(all, a, b, c, d);
    for (const bool largest : {false, true}) {
        Value extreme[3] = {0.0, 0.0, 0.0};
        const unsigned numExtreme = Opm::cubicExtremeRoot(extreme, a, b, c, d, largest);
        const unsigned idx = largest ? numAll - 1 : 0;
        if (numExtreme != numAll || !sameBits(extreme[idx], all[idx])) {
            ++mismatches;
        }
    }
    return mismatches;
}

} // namespace

BOOST_AUTO_TEST_CASE(ExtremeRootEqualsSortedRoot)
{
    std::mt19937 generator(42);
    std::uniform_real_distribution<Scalar> uniform(0.0, 1.0);
    int mismatches = 0;
    int threeRoots = 0;
    // Cubics of the equation of state, Z^3 + a2 Z^2 + a3 Z + a4, over a wide
    // range of A and B for Peng-Robinson's m1, m2.
    const Scalar m1 = 1 + std::sqrt(2.0);
    const Scalar m2 = 1 - std::sqrt(2.0);
    for (int k = 0; k < 40000; ++k) {
        const Scalar A = 2.0 * uniform(generator);
        const Scalar B = 0.3 * uniform(generator);
        const Scalar a2 = (m1 + m2 - 1) * B - 1;
        const Scalar a3 = A + m1 * m2 * B * B - (m1 + m2) * B * (B + 1);
        const Scalar a4 = -A * B - m1 * m2 * B * B * (B + 1);
        Scalar roots[3];
        threeRoots += Opm::cubicRoots(roots, 1.0, a2, a3, a4) == 3;
        mismatches += extremeRootMismatches<Scalar>(1.0, a2, a3, a4);
        const Eval e2 = Eval::createVariable(a2, 0);
        const Eval e3 = Eval::createVariable(a3, 1);
        const Eval e4 = Eval::createVariable(a4, 2);
        mismatches += extremeRootMismatches<Eval>(Eval(1.0), e2, e3, e4);
    }
    // Double and triple roots, and roots a small gap apart.
    for (const Scalar gap : {0.0, 1e-12, 1e-9, 1e-7, 1e-6, 1e-5, 1e-4, 1e-2}) {
        for (const Scalar r : {0.05, 0.3, 0.9}) {
            // (Z - r)(Z - r - gap)(Z - s) for s below, between and above.
            for (const Scalar s : {0.01, r + gap / 2, 1.5}) {
                const Scalar a2 = -(r + (r + gap) + s);
                const Scalar a3 = r * (r + gap) + r * s + (r + gap) * s;
                const Scalar a4 = -r * (r + gap) * s;
                mismatches += extremeRootMismatches<Scalar>(1.0, a2, a3, a4);
                mismatches += extremeRootMismatches<Eval>(Eval(1.0), Eval::createVariable(a2, 0),
                                                          Eval::createVariable(a3, 1),
                                                          Eval::createVariable(a4, 2));
            }
        }
    }
    BOOST_CHECK_GT(threeRoots, 1000);
    BOOST_CHECK_EQUAL(mismatches, 0);
}

BOOST_AUTO_TEST_CASE(MolarVolumeDerivativesFromTheCubic)
{
    // The molar volume on evaluations takes the value of the closed form on
    // evaluations to the last bit, and derivatives that agree with it to
    // round-off.
    const auto closedFormRoot = [](const Eval& A, const Eval& B, const Scalar m1,
                                   const Scalar m2, const bool gas) {
        const Eval a1 = 1.0;
        const Eval a2 = (m1 + m2 - 1) * B - 1;
        const Eval a3 = A + m1 * m2 * B * B - (m1 + m2) * B * (B + 1);
        const Eval a4 = -A * B - m1 * m2 * B * B * (B + 1);
        Eval Z[3] = {0.0, 0.0, 0.0};
        const int numSol = Opm::cubicRoots(Z, a1, a2, a3, a4);
        return numSol == 3 ? ((gas || !(Z[0] > B)) ? Z[2] : Z[0]) : Z[0];
    };
    Scalar largest = 0.0;
    for (const auto eos : eosTypes) {
        initFluidSystem(eos);
        for (const auto& s : states) {
            const auto fs = fluidState<Eval>(s);
            for (const unsigned phaseIdx : {FluidSystem::oilPhaseIdx, FluidSystem::gasPhaseIdx}) {
                FluidSystem::ParameterCache<Eval> cache(0);
                cache.updatePhase(fs, phaseIdx);
                const Scalar m1 = Opm::getValue(cache.m1(phaseIdx));
                const Scalar m2 = Opm::getValue(cache.m2(phaseIdx));
                const Eval RT_p = Opm::Constants<Scalar>::R * fs.temperature(phaseIdx)
                    / fs.pressure(phaseIdx);
                const Eval expected = closedFormRoot(cache.A(phaseIdx), cache.B(phaseIdx), m1, m2,
                                                     phaseIdx == FluidSystem::gasPhaseIdx)
                    * RT_p;
                const Eval volume = cache.molarVolume(phaseIdx);
                BOOST_CHECK(sameBits(volume.value(), expected.value()));
                for (int i = 0; i < Eval::numVars; ++i) {
                    const Scalar scale = std::max(std::abs(expected.derivative(i)),
                                                  1e-12 * std::abs(expected.value()));
                    largest = std::max(largest,
                                       std::abs(volume.derivative(i) - expected.derivative(i)) / scale);
                }
            }
        }
    }
    BOOST_TEST_MESSAGE("largest relative difference of the derivatives: " << largest);
    BOOST_CHECK_LT(largest, 1e-10);
}

BOOST_AUTO_TEST_CASE(PhasesFromValuesAgreeWithPhaseUpdates)
{
    // The molar volumes and volume shifts of both phases from the equation of
    // state on values agree with those of updatePhase() to round-off, values
    // and derivatives; with a temperature that carries a derivative they are
    // those of updatePhase().
    Scalar largestValue = 0.0;
    Scalar largestDerivative = 0.0;
    const auto compare = [&](const Eval& expected, const Eval& actual) {
        const Scalar value = std::abs(expected.value());
        largestValue = std::max(largestValue, std::abs(actual.value() - expected.value())
                                / std::max(value, 1e-300));
        for (int i = 0; i < Eval::numVars; ++i) {
            const Scalar scale = std::max(std::abs(expected.derivative(i)), 1e-12 * value);
            largestDerivative = std::max(largestDerivative,
                                         std::abs(actual.derivative(i) - expected.derivative(i))
                                         / std::max(scale, 1e-300));
        }
    };
    for (const auto eos : eosTypes) {
        initFluidSystem(eos);
        for (const auto& s : states) {
            auto fs = fluidState<Eval>(s);
            // A gas phase of another composition than the oil phase.
            std::array<Eval, numComponents> y;
            Eval sum = 0.0;
            for (int c = 0; c < numComponents; ++c) {
                y[c] = fs.moleFraction(FluidSystem::gasPhaseIdx, c) * (1.0 + 0.3 * c);
                sum += y[c];
            }
            for (int c = 0; c < numComponents; ++c) {
                y[c] /= sum;
            }
            fs.setMoleFractions(FluidSystem::gasPhaseIdx, y);

            FluidSystem::ParameterCache<Eval> expected(0);
            expected.updatePhase(fs, FluidSystem::oilPhaseIdx);
            expected.updatePhase(fs, FluidSystem::gasPhaseIdx);
            FluidSystem::ParameterCache<Eval> fromValues(0);
            fromValues.updatePhasesFromValues(fs);
            for (const unsigned phaseIdx : {FluidSystem::oilPhaseIdx, FluidSystem::gasPhaseIdx}) {
                compare(expected.molarVolume(phaseIdx), fromValues.molarVolume(phaseIdx));
                compare(expected.correctedMolarVolume(phaseIdx),
                        fromValues.correctedMolarVolume(phaseIdx));
                BOOST_CHECK_LT(std::abs(fromValues.phaseVolumeShift(phaseIdx).value()
                                        - expected.phaseVolumeShift(phaseIdx).value()),
                               1e-13 * std::abs(expected.molarVolume(phaseIdx).value()));
            }

            // A temperature with a derivative: updatePhase() itself.
            auto thermal = fs;
            thermal.setTemperature(Eval::createVariable(s.temperature, Eval::numVars - 1));
            FluidSystem::ParameterCache<Eval> thermalExpected(0);
            thermalExpected.updatePhase(thermal, FluidSystem::oilPhaseIdx);
            thermalExpected.updatePhase(thermal, FluidSystem::gasPhaseIdx);
            FluidSystem::ParameterCache<Eval> thermalFromValues(0);
            thermalFromValues.updatePhasesFromValues(thermal);
            for (const unsigned phaseIdx : {FluidSystem::oilPhaseIdx, FluidSystem::gasPhaseIdx}) {
                BOOST_CHECK(sameBits(thermalExpected.molarVolume(phaseIdx),
                                     thermalFromValues.molarVolume(phaseIdx)));
                BOOST_CHECK(sameBits(thermalExpected.phaseVolumeShift(phaseIdx),
                                     thermalFromValues.phaseVolumeShift(phaseIdx)));
            }
        }
    }
    BOOST_TEST_MESSAGE("largest relative difference of the values: " << largestValue
                       << ", of the derivatives: " << largestDerivative);
    BOOST_CHECK_LT(largestValue, 1e-13);
    BOOST_CHECK_LT(largestDerivative, 1e-9);
}

BOOST_AUTO_TEST_CASE(RootFromLastRootIsTheClosedFormRoot)
{
    // A cache on values that is updated along a path of states solves each
    // cubic from the root the phase took last; its molar volumes are those
    // of a fresh cache, which takes the closed form, to round-off: the same
    // root of the cubic, also where the path crosses between one and three
    // roots and where the liquid takes the largest root.
    Scalar largest = 0.0;
    int steps = 0;
    for (const auto eos : eosTypes) {
        initFluidSystem(eos);
        for (const Scalar T : {280.0, 320.0, 380.0, 450.0, 520.0}) {
            FluidSystem::ParameterCache<Scalar> kept(0);
            for (int k = 0; k <= 200; ++k) {
                // Up and down in pressure, through the composition range.
                const Scalar s = k / 200.0;
                const Scalar p = 1e5 + 3e7 * (s < 0.5 ? 2 * s : 2 - 2 * s);
                const Scalar light = 0.05 + 0.9 * s;
                const State state {p, T, {0.1, light * 0.9, 1.0 - 0.1 - light * 0.9}};
                const auto fs = fluidState<Scalar>(state);
                for (const unsigned phaseIdx : {FluidSystem::oilPhaseIdx,
                                                FluidSystem::gasPhaseIdx}) {
                    kept.updatePhase(fs, phaseIdx);
                    FluidSystem::ParameterCache<Scalar> fresh(0);
                    fresh.updatePhase(fs, phaseIdx);
                    const Scalar expected = fresh.molarVolume(phaseIdx);
                    largest = std::max(largest, std::abs(kept.molarVolume(phaseIdx) - expected)
                                       / expected);
                    ++steps;
                }
            }
        }
    }
    BOOST_TEST_MESSAGE("largest relative difference of " << steps << " molar volumes: "
                       << largest);
    BOOST_CHECK_LT(largest, 1e-12);
}

BOOST_AUTO_TEST_CASE(PhaseMoleFractionsAtOnceEqualOneAtATime)
{
    initFluidSystem(EOSType::PR);
    for (const auto& s : states) {
        auto one = fluidState<Eval>(states.front());
        auto all = one;
        std::array<Eval, numComponents> x;
        for (int c = 0; c < numComponents; ++c) {
            x[c] = Eval::createVariable(s.composition[c] * 1.1, c);
            one.setMoleFraction(FluidSystem::gasPhaseIdx, c, x[c]);
        }
        all.setMoleFractions(FluidSystem::gasPhaseIdx, x);
        BOOST_CHECK(sameBits(one.averageMolarMass(FluidSystem::gasPhaseIdx),
                             all.averageMolarMass(FluidSystem::gasPhaseIdx)));
        for (int c = 0; c < numComponents; ++c) {
            BOOST_CHECK(sameBits(one.moleFraction(FluidSystem::gasPhaseIdx, c),
                                 all.moleFraction(FluidSystem::gasPhaseIdx, c)));
            BOOST_CHECK(sameBits(one.massFraction(FluidSystem::gasPhaseIdx, c),
                                 all.massFraction(FluidSystem::gasPhaseIdx, c)));
        }
    }
}

BOOST_AUTO_TEST_CASE(RememberedComponentViscosityIsTheComputedOne)
{
    // The low-pressure term of each component is remembered between calls at
    // a temperature without derivatives. The viscosity must be the one
    // computed afresh, to the last bit, also after the temperature changed
    // and changed back; a temperature with a derivative is not remembered.
    initFluidSystem(EOSType::PR);
    const State& s = states[1];
    const auto viscosity = [&s](const Eval& T) {
        auto fs = fluidState<Eval>(s);
        fs.setTemperature(T);
        FluidSystem::ParameterCache<Eval> cache(0);
        cache.updatePhase(fs, FluidSystem::gasPhaseIdx);
        return FluidSystem::viscosity(fs, cache, FluidSystem::gasPhaseIdx);
    };
    Eval withDerivative = Eval::createVariable(s.temperature, 3);
    const Eval computed = viscosity(withDerivative);
    const Eval first = viscosity(Eval(s.temperature));
    const Eval other = viscosity(Eval(s.temperature + 10.0));
    const Eval again = viscosity(Eval(s.temperature));
    BOOST_CHECK(sameBits(first.value(), computed.value()));
    BOOST_CHECK(sameBits(again.value(), computed.value()));
    for (int i = 0; i < 3; ++i) {
        BOOST_CHECK(first.derivative(i) == computed.derivative(i));
        BOOST_CHECK(again.derivative(i) == computed.derivative(i));
    }
    BOOST_CHECK(other.value() != computed.value());
    BOOST_CHECK(computed.derivative(3) != 0.0);
    BOOST_CHECK(again.derivative(3) == 0.0);
}

namespace
{

class ExposedPtFlash : public Opm::PTFlash<Scalar, FluidSystem>
{
    using Base = Opm::PTFlash<Scalar, FluidSystem>;

public:
    using Base::isTrivialSolution_;
    using Base::phaseStabilityTest_;
    using Base::trivialSolutionMeasure_;
};

} // namespace

BOOST_AUTO_TEST_CASE(TrivialSolutionTestIsThatOfTheMeasure)
{
    std::mt19937 generator(7);
    int trivial = 0;
    for (const Scalar width : {1e-4, 1e-3, 3e-3, 5e-3, 1e-2, 2e-2, 1e-1}) {
        std::uniform_real_distribution<Scalar> ratio(1.0 - width, 1.0 + width);
        for (int k = 0; k < 2000; ++k) {
            Dune::FieldVector<Scalar, numComponents> K;
            for (int c = 0; c < numComponents; ++c) {
                K[c] = ratio(generator);
            }
            const bool expected = ExposedPtFlash::trivialSolutionMeasure_(K) < 1e-5;
            BOOST_CHECK_EQUAL(ExposedPtFlash::isTrivialSolution_(K), expected);
            trivial += expected;
        }
    }
    // The band edges and invalid ratios.
    for (const Scalar k0 : {0.99, 1.01, 0.0, -1.0, std::nan(""), 1e300}) {
        Dune::FieldVector<Scalar, numComponents> K(1.0);
        K[0] = k0;
        BOOST_CHECK_EQUAL(ExposedPtFlash::isTrivialSolution_(K),
                          ExposedPtFlash::trivialSolutionMeasure_(K) < 1e-5);
    }
    BOOST_CHECK_GT(trivial, 100);
}

BOOST_AUTO_TEST_CASE(StabilityTestOnOneCacheEqualsOwnCaches)
{
    // The stability test on a cache that the flash shares between its stages,
    // with the two trials sharing the feed's coefficients, gives the ratios
    // of the trials on caches of their own.
    for (const auto eos : eosTypes) {
        initFluidSystem(eos);
        for (const Scalar p : {20e5, 60e5, 100e5, 150e5, 250e5}) {
            for (const Scalar T : {280.0, 320.0, 380.0, 450.0}) {
                const State s {p, T, {0.4, 0.3, 0.3}};
                auto own = fluidState<Scalar>(s);
                Dune::FieldVector<Scalar, numComponents> z, K_own, K_shared;
                for (int c = 0; c < numComponents; ++c) {
                    z[c] = s.composition[c];
                    K_own[c] = own.wilsonK_(c, 0);
                }
                K_shared = K_own;
                auto shared = own;
                bool stable_own = false;
                bool stable_shared = false;
                ExposedPtFlash::phaseStabilityTest_(stable_own, K_own, own, z, 0, 0);
                FluidSystem::ParameterCache<Scalar> cache(0);
                ExposedPtFlash::phaseStabilityTest_(stable_shared, K_shared, shared, z, 0, 0,
                                                    &cache);
                BOOST_CHECK_EQUAL(stable_own, stable_shared);
                for (int c = 0; c < numComponents; ++c) {
                    // With the cubics solved from the roots a cache took last,
                    // which a shared cache holds from other trials, the ratios
                    // agree to round-off; with the closed form, to the bit.
                    if constexpr (OPM_CUBIC_ROOT_FROM_LAST_ROOT) {
                        BOOST_CHECK_SMALL((K_own[c] - K_shared[c]) / K_own[c], 1e-8);
                    } else {
                        BOOST_CHECK(sameBits(K_own[c], K_shared[c]));
                    }
                }
            }
        }
    }
}
