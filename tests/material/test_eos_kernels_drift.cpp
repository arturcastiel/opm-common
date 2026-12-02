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
 * The slopes of ln phi and of the phase properties that the fluid system
 * gives on values (fugacityCoefficientsAndDerivatives(),
 * phasePropertyDerivatives(), from generated code) against automatic
 * differentiation of the equation of state, the volume translation, the
 * density and the LBC viscosity as the C++ computes them, and their values
 * against the C++ on values, at many random
 * states of fluids of 2, 3 and 6 components, for every equation of state:
 * a change of the C++ that the generated code does not follow fails here.
 *
 * The temperature derivatives (phaseTemperatureDerivatives()): d ln phi_i/dT
 * and dS/dT of S = sum_i x_i ln phi_i of MixtureEnthalpy against automatic
 * differentiation, the derivatives of dS/dT in x, p and T against central
 * differences of that (with Richardson extrapolation).
 */
#include "config.h"

#define BOOST_TEST_MODULE EosKernelsDrift
#include <boost/test/unit_test.hpp>

#include <opm/material/Constants.hpp>
#include <opm/material/constraintsolvers/MixtureEnthalpy.hpp>
#include <opm/material/densead/Evaluation.hpp>
#include <opm/material/densead/Math.hpp>
#include <opm/material/fluidstates/CompositionalFluidState.hpp>
#include <opm/material/fluidsystems/GenericOilGasWaterFluidSystem.hpp>

#include <opm/input/eclipse/EclipseState/Compositional/CompositionalConfig.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <random>
#include <string>
#include <vector>

namespace {

using Scalar = double;
using EOSType = Opm::CompositionalConfig::EOSType;

struct Component
{
    const char* name;
    Scalar molarMass, criticalTemperature, criticalPressure, criticalVolume, acentricFactor, volumeShift;
};

// Light to heavy, with volume shifts of both signs and a zero one, and acentric
// factors on both sides of PRCORR's 0.49.
const std::array<Component, 6> components {{
    {"C1", 0.016043, 190.6, 46.0e5, 0.0986, 0.008, -0.154},
    {"CO2", 0.044010, 304.2, 73.8e5, 0.0940, 0.225, 0.0},
    {"C3", 0.044097, 369.8, 42.5e5, 0.2030, 0.152, -0.089},
    {"C6", 0.086178, 507.4, 30.1e5, 0.3700, 0.296, -0.010},
    {"C10", 0.142285, 617.7, 21.1e5, 0.6030, 0.490, 0.050},
    {"C20", 0.282550, 755.0, 14.0e5, 1.0000, 0.750, 0.100},
}};

template <int N>
using FluidSystem = Opm::GenericOilGasWaterFluidSystem<Scalar, N, false>;

// The components of a fluid of N components: the lightest and the heaviest, then the others.
template <int N>
void setUp()
{
    using FS = FluidSystem<N>;
    FS::init();
    const std::array<int, 6> order {0, 5, 2, 4, 1, 3};
    for (int c = 0; c < N; ++c) {
        const auto& e = components[order[c]];
        FS::addComponent(typename FS::ComponentParam{e.name, e.molarMass, e.criticalTemperature,
                                                     e.criticalPressure, e.criticalVolume, e.acentricFactor,
                                                     e.volumeShift});
    }
    std::vector<Scalar> bic(N * (N - 1) / 2);
    for (std::size_t k = 0; k < bic.size(); ++k) {
        bic[k] = 0.01 * static_cast<Scalar>(k % 5);
    }
    FS::setInteractionCoefficients(bic);
}

struct Largest
{
    Scalar lnPhi = 0, lnPhiComposition = 0, lnPhiPressure = 0, value = 0, slope = 0;
    Scalar temperature = 0, secondOrder = 0;
    long phases = 0, properties = 0, temperatureStates = 0, secondOrderChecks = 0;
};

// The gradient of S = sum_i x_i ln phi_i (MixtureEnthalpy's closed form) in (x, p, T) and d ln phi_i/dT, by
// automatic differentiation of the C++ at a state of the phase; false where the C++ throws.
template <int N>
bool temperatureByAd(const std::array<Scalar, N>& x, const Scalar p, const Scalar T, const unsigned phaseIdx,
                     std::array<Scalar, N + 2>& sumSlopes, std::array<Scalar, N>& lnPhiSlopes)
{
    using FS = FluidSystem<N>;
    using Eval = Opm::DenseAd::Evaluation<Scalar, N + 2>;
    Opm::CompositionalFluidState<Eval, FS> ad;
    ad.setPressure(phaseIdx, Eval::createVariable(p, N));
    ad.setTemperature(Eval::createVariable(T, N + 1));
    for (int c = 0; c < N; ++c) {
        ad.setMoleFraction(phaseIdx, c, Eval::createVariable(x[c], c));
    }
    typename FS::template ParameterCache<Eval> cache(0);
    try {
        cache.updatePhase(ad, phaseIdx);
    }
    catch (const Opm::NumericalProblem&) {
        return false;
    }
    const Eval S = Opm::MixtureEnthalpy<Scalar, FS>::phaseSumLnPhiOfCache(ad, cache, phaseIdx);
    for (int k = 0; k < N + 2; ++k) {
        sumSlopes[k] = S.derivative(k);
    }
    for (int i = 0; i < N; ++i) {
        lnPhiSlopes[i] = log(FS::fugacityCoefficient(ad, cache, phaseIdx, i)).derivative(N + 1);
    }
    return true;
}

// The derivatives of dS/dT in x_j, p and T (slot k of temperatureByAd()) by central differences of dS/dT from
// automatic differentiation, with steps h and 2h combined by Richardson extrapolation; false where a state of the
// stencil cannot be evaluated or the forward and backward differences over h or over 2h disagree (the root changes
// inside the stencil).
template <int N>
bool secondOrderByDifferences(std::array<Scalar, N> x, Scalar p, Scalar T, const unsigned phaseIdx, const int k,
                              const Scalar h, Scalar& derivative)
{
    std::array<Scalar, N + 2> sumSlopes;
    std::array<Scalar, N> lnPhiSlopes;
    const auto dSdT = [&](const Scalar shift, Scalar& value) {
        std::array<Scalar, N> xs = x;
        Scalar ps = p, Ts = T;
        (k < N ? xs[k] : (k == N ? ps : Ts)) += shift;
        if (!temperatureByAd<N>(xs, ps, Ts, phaseIdx, sumSlopes, lnPhiSlopes)) {
            return false;
        }
        value = sumSlopes[N + 1];
        return true;
    };
    Scalar m2, m1, c0, p1, p2;
    if (!dSdT(-2 * h, m2) || !dSdT(-h, m1) || !dSdT(0.0, c0) || !dSdT(h, p1) || !dSdT(2 * h, p2)) {
        return false;
    }
    const auto agree = [](const Scalar forward, const Scalar backward) {
        return std::abs(forward - backward) <= 1e-3 * std::max(std::abs(forward), std::abs(backward));
    };
    if (!agree((p1 - c0) / h, (c0 - m1) / h) || !agree((p2 - c0) / (2 * h), (c0 - m2) / (2 * h))) {
        return false;
    }
    derivative = (4.0 * (p1 - m1) / (2 * h) - (p2 - m2) / (4 * h)) / 3.0;
    return true;
}

// The fluid system's temperature derivatives of a phase against automatic differentiation and differences.
template <int N>
void compareTemperatureDerivatives(const std::array<Scalar, N>& x, const Scalar p, const Scalar T,
                                   const unsigned phaseIdx,
                                   const typename FluidSystem<N>::PhaseTemperatureDerivatives& traced,
                                   Largest& largest)
{
    std::array<Scalar, N + 2> sumSlopes;
    std::array<Scalar, N> lnPhiSlopes;
    if (!temperatureByAd<N>(x, p, T, phaseIdx, sumSlopes, lnPhiSlopes)) {
        return;
    }
    ++largest.temperatureStates;
    // dimensionless ln phi and S: a temperature derivative on the scale 1 / T
    for (int i = 0; i < N; ++i) {
        const Scalar difference = std::abs(traced.lnPhi[i] - lnPhiSlopes[i])
                                / std::max(std::abs(lnPhiSlopes[i]), 1.0 / T);
        largest.temperature = std::max(largest.temperature, difference);
        BOOST_CHECK_SMALL(difference, 1e-8);
    }
    const Scalar dSdT = sumSlopes[N + 1];
    const Scalar difference = std::abs(traced.sumLnPhi - dSdT) / std::max(std::abs(dSdT), 1.0 / T);
    largest.temperature = std::max(largest.temperature, difference);
    BOOST_CHECK_SMALL(difference, 1e-8);

    Scalar compositionScale = 1.0 / T;
    for (int j = 0; j < N; ++j) {
        compositionScale = std::max(compositionScale, std::abs(traced.sumLnPhiSlopes[j]));
    }
    for (int k = 0; k < N + 2; ++k) {
        if (k < N && x[k] < 1e-4) {
            continue;
        }
        const Scalar h = k < N ? 1e-4 * x[k] : (k == N ? 1e-4 * p : 1e-4 * T);
        Scalar reference;
        if (!secondOrderByDifferences<N>(x, p, T, phaseIdx, k, h, reference)) {
            continue;
        }
        ++largest.secondOrderChecks;
        const Scalar scale = k < N ? compositionScale
                                   : std::max({std::abs(reference), std::abs(dSdT) / (k == N ? p : T),
                                               1.0 / (T * (k == N ? p : T))});
        const Scalar d = std::abs(traced.sumLnPhiSlopes[k] - reference) / scale;
        largest.secondOrder = std::max(largest.secondOrder, d);
        BOOST_CHECK_SMALL(d, 1e-6);
    }
}

// One phase at a random state: the fluid system's slopes against automatic
// differentiation in the phase's mole fractions and pressure.
template <int N>
void comparePhase(std::mt19937& random, unsigned phaseIdx, Largest& largest)
{
    using FS = FluidSystem<N>;
    using Eval = Opm::DenseAd::Evaluation<Scalar, N + 1>;
    std::uniform_real_distribution<Scalar> unit(0.0, 1.0);
    const Scalar p = std::exp(std::log(1e5) + unit(random) * std::log(500.0));
    const Scalar T = 250.0 + 350.0 * unit(random);
    std::array<Scalar, N> x;
    Scalar sum = 0.0;
    for (auto& xi : x) {
        xi = -std::log(1.0 - unit(random));
        sum += xi;
    }
    for (auto& xi : x) {
        xi /= sum;
    }

    Opm::CompositionalFluidState<Scalar, FS> fs;
    Opm::CompositionalFluidState<Eval, FS> ad;
    fs.setPressure(phaseIdx, p);
    fs.setTemperature(T);
    ad.setPressure(phaseIdx, Eval::createVariable(p, N));
    ad.setTemperature(Eval(T));
    for (int c = 0; c < N; ++c) {
        fs.setMoleFraction(phaseIdx, c, x[c]);
        ad.setMoleFraction(phaseIdx, c, Eval::createVariable(x[c], c));
    }
    typename FS::template ParameterCache<Scalar> cache(0);
    typename FS::template ParameterCache<Eval> adCache(0);
    try {
        cache.updatePhase(fs, phaseIdx);
        adCache.updatePhase(ad, phaseIdx);
    }
    catch (const Opm::NumericalProblem&) {
        return;
    }
    std::array<Eval, N> lnPhiAd;
    for (int i = 0; i < N; ++i) {
        lnPhiAd[i] = log(FS::fugacityCoefficient(ad, adCache, phaseIdx, i));
    }
    // a clamped coefficient has no slopes of its own
    for (int i = 0; i < N; ++i) {
        if (!(std::abs(lnPhiAd[i].value()) < std::log(1e10) - 1.0)) {
            return;
        }
    }
    std::array<Scalar, N> coefficients, dp, onValues;
    std::array<std::array<Scalar, N>, N> dx;
    FS::fugacityCoefficientsAndDerivatives(fs, cache, phaseIdx, coefficients, &dx, &dp);
    FS::fugacityCoefficients(fs, cache, phaseIdx, onValues);
    ++largest.phases;
    for (int i = 0; i < N; ++i) {
        Scalar rowMax = 0.0;
        for (int j = 0; j < N; ++j) {
            rowMax = std::max(rowMax, std::abs(lnPhiAd[i].derivative(j)));
        }
        // the values are those of the C++ on values (automatic differentiation computes the root of the cubic in
        // its own operations, so its values differ by round-off)
        const Scalar lnPhi = std::log(coefficients[i]);
        const Scalar valueDifference
            = std::abs(lnPhi - std::log(onValues[i])) / std::max(1.0, std::abs(lnPhi));
        largest.lnPhi = std::max(largest.lnPhi, valueDifference);
        BOOST_CHECK_SMALL(valueDifference, 1e-13);
        for (int j = 0; j < N; ++j) {
            const Scalar difference = std::abs(dx[i][j] - lnPhiAd[i].derivative(j)) / rowMax;
            largest.lnPhiComposition = std::max(largest.lnPhiComposition, difference);
            BOOST_CHECK_SMALL(difference, 1e-8);
        }
        const Scalar pd = p * lnPhiAd[i].derivative(N);
        const Scalar difference = std::abs(p * dp[i] - pd) / std::max(1.0, std::abs(pd));
        largest.lnPhiPressure = std::max(largest.lnPhiPressure, difference);
        BOOST_CHECK_SMALL(difference, 1e-8);
    }

    typename FS::PhaseTemperatureDerivatives temperature;
    if (FS::phaseTemperatureDerivatives(fs, cache, phaseIdx, temperature)) {
        compareTemperatureDerivatives<N>(x, p, T, phaseIdx, temperature, largest);
    }

    typename FS::PhasePropertyValues values;
    typename FS::PhasePropertySlopes slopes;
    if (!FS::phasePropertyDerivatives(fs, cache, phaseIdx, values, slopes)) {
        return;
    }
    ++largest.properties;
    const Scalar R = Opm::Constants<Scalar>::R;
    const std::array<Eval, FS::numPhaseProperties> property {
        adCache.correctedMolarVolume(phaseIdx),
        (adCache.molarVolume(phaseIdx) * ad.pressure(phaseIdx)) / (R * ad.temperature(phaseIdx)),
        FS::density(ad, adCache, phaseIdx),
        FS::viscosity(ad, adCache, phaseIdx)};
    const std::array<Scalar, FS::numPhaseProperties> propertyOnValues {
        cache.correctedMolarVolume(phaseIdx),
        (cache.molarVolume(phaseIdx) * p) / (R * T),
        FS::density(fs, cache, phaseIdx),
        FS::viscosity(fs, cache, phaseIdx)};
    for (int q = 0; q < FS::numPhaseProperties; ++q) {
        const Scalar value = property[q].value();
        const Scalar valueDifference = std::abs(values[q] - propertyOnValues[q]) / std::abs(propertyOnValues[q]);
        largest.value = std::max(largest.value, valueDifference);
        BOOST_CHECK_SMALL(valueDifference, 1e-13);
        for (int j = 0; j <= N; ++j) {
            const Scalar scale = std::max(std::abs(property[q].derivative(j)), std::abs(value) / (j == N ? p : 1.0));
            const Scalar difference = std::abs(slopes[q][j] - property[q].derivative(j)) / scale;
            largest.slope = std::max(largest.slope, difference);
            BOOST_CHECK_SMALL(difference, 1e-8);
        }
    }
}

template <int N>
void compareFluid(const int statesPerEos)
{
    setUp<N>();
    std::mt19937 random(20261202 + N);
    for (const auto eos : {EOSType::PR, EOSType::PRCORR, EOSType::RK, EOSType::SRK}) {
        FluidSystem<N>::setEosType(eos);
        Largest largest;
        for (int k = 0; k < statesPerEos; ++k) {
            for (const unsigned phaseIdx : {0u, 1u}) {
                comparePhase<N>(random, phaseIdx, largest);
            }
        }
        BOOST_TEST_MESSAGE(N << " components, EoS " << static_cast<int>(eos) << ": " << largest.phases
                           << " phases, " << largest.properties << " with generated properties; largest relative "
                           "differences: ln phi " << largest.lnPhi << ", d/dx " << largest.lnPhiComposition
                           << ", p d/dp " << largest.lnPhiPressure << ", properties " << largest.value
                           << ", their slopes " << largest.slope << "; " << largest.temperatureStates
                           << " with temperature derivatives: d/dT " << largest.temperature << ", "
                           << largest.secondOrderChecks << " second derivatives against differences "
                           << largest.secondOrder);
        // the comparison does not pass by leaving most states out
        BOOST_CHECK_GT(largest.phases, statesPerEos);
        BOOST_CHECK_GT(largest.properties, largest.phases / 2);
        BOOST_CHECK_GT(largest.temperatureStates, largest.phases / 2);
        BOOST_CHECK_GT(largest.secondOrderChecks, largest.temperatureStates * N);
    }
}

} // anonymous namespace

BOOST_AUTO_TEST_CASE(TwoComponents) { compareFluid<2>(500); }
BOOST_AUTO_TEST_CASE(ThreeComponents) { compareFluid<3>(500); }
BOOST_AUTO_TEST_CASE(SixComponents) { compareFluid<6>(500); }
