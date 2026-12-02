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
 * \brief The combined (bordered) Newton stage of the P-H flash: from a cold
 *        start, with the analytic Jacobian, a feed of one component and a
 *        nearly pure one, and the sensitivities of an answer.
 *
 * Every answer is compared with the bracket search alone at a tight
 * temperature tolerance (1e-9 K) and a tight isothermal flash (1e-11), on
 * the same (p, h, z). The fluids are those of opmflash's built-in C1, C10
 * and CO2, with k(C1, C10) = 0.0411, and their ideal-gas heat capacities.
 */
#include "config.h"

#define OPM_FLASH_STATISTICS 1

#define BOOST_TEST_MODULE PhFlashBordered
#include <boost/test/unit_test.hpp>

#include <opm/material/components/C1.hpp>
#include <opm/material/components/C10.hpp>
#include <opm/material/components/ComponentCp.hpp>
#include <opm/material/components/SimpleCO2.hpp>
#include <opm/material/constraintsolvers/FlashStatistics.hpp>
#include <opm/material/constraintsolvers/MixtureEnthalpy.hpp>
#include <opm/material/constraintsolvers/PHFlash.hpp>
#include <opm/material/constraintsolvers/PTFlash.hpp>
#include <opm/material/constraintsolvers/PTFlashMethod.hpp>
#include <opm/material/densead/Evaluation.hpp>
#include <opm/material/fluidstates/CompositionalFluidState.hpp>
#include <opm/material/fluidsystems/GenericOilGasWaterFluidSystem.hpp>

#include <array>
#include <cmath>
#include <vector>

using Scalar = double;
using Opm::EnthalpyModel;
using Opm::PTFlashMethod;

namespace {

constexpr double ptTolerance = 1e-8;
constexpr double tightPtTolerance = 1e-11;
constexpr unsigned region = 0;

// The fluid of a test: the generic system with n components, its state type,
// its flashes and its search configuration (eos_departure, 250-600 K).
template <int n>
struct Fluid
{
    using FluidSystem = Opm::GenericOilGasWaterFluidSystem<Scalar, n, false>;
    using Evaluation = Opm::DenseAd::Evaluation<Scalar, n + 1>;
    using State = Opm::CompositionalFluidState<Evaluation, FluidSystem>;
    using PtFlash = Opm::PTFlash<Scalar, FluidSystem>;
    using PhFlash = Opm::PHFlash<Scalar, FluidSystem>;
    using Enthalpy = Opm::MixtureEnthalpy<Scalar, FluidSystem>;
    using Config = typename PhFlash::Config;

    static inline Opm::CpTable<Scalar, n> cpTable{};

    template <class Component>
    static void add()
    {
        using CompParam = typename FluidSystem::ComponentParam;
        FluidSystem::addComponent(CompParam{Component::name(), Component::molarMass(),
                                            Component::criticalTemperature(),
                                            Component::criticalPressure(),
                                            Component::criticalVolume(),
                                            Component::acentricFactor()});
    }

    static Config config()
    {
        Config cfg;
        cfg.cpTable = cpTable;
        cfg.model = EnthalpyModel::eos_departure;
        cfg.tempMin = 250.;
        cfg.tempMax = 600.;
        cfg.newtonStart = true;
        return cfg;
    }

    // The bracket search alone, tight.
    static Config tightConfig()
    {
        Config cfg = config();
        cfg.newtonStart = false;
        cfg.pureComponent = false;
        cfg.temperatureTolerance = 1e-9;
        return cfg;
    }

    // A state as opmflash makes it: Wilson K, L = -1 (no split, no label).
    static State coldState(const double p, const double T, const std::array<double, n>& z)
    {
        State fs;
        fs.setPressure(FluidSystem::oilPhaseIdx, Evaluation::createVariable(p, 0));
        fs.setPressure(FluidSystem::gasPhaseIdx, Evaluation::createVariable(p, 0));
        fs.setTemperature(T);
        for (int c = 0; c < n; ++c) {
            fs.setMoleFraction(c, z[c]);
        }
        for (int c = 0; c < n; ++c) {
            fs.setKvalue(c, fs.wilsonK_(c, region));
        }
        fs.setLvalue(-1.0);
        return fs;
    }

    // A state flashed at (p, T): the state a simulator carries.
    static State carriedState(const double p, const double T, const std::array<double, n>& z)
    {
        State fs = coldState(p, T, z);
        PtFlash::solve(fs, PTFlashMethod::SsiNewton, ptTolerance, region);
        return fs;
    }

    static double enthalpy(const State& fs)
    {
        return Enthalpy::mixtureEnthalpy(fs, cpTable, region, EnthalpyModel::eos_departure);
    }

    // The answer of the tight bracket search at (p, h, z).
    static State reference(const double p, const double h, const std::array<double, n>& z)
    {
        State fs = coldState(p, 425., z);
        BOOST_REQUIRE(PhFlash::solve(fs, h, tightConfig(), PTFlashMethod::SsiNewton,
                                     tightPtTolerance, region));
        return fs;
    }

    static double T(const State& fs)
    {
        return Opm::getValue(fs.temperature(0));
    }

    static double L(const State& fs)
    {
        return Opm::getValue(fs.L());
    }

    static bool twoPhase(const State& fs)
    {
        return L(fs) > 0.0 && L(fs) < 1.0;
    }
};

using Binary = Fluid<2>;  // C1, C10
using Ternary = Fluid<3>; // CO2, C1, C10

struct Components
{
    Components()
    {
        Binary::FluidSystem::init();
        Binary::add<Opm::C1<Scalar>>();
        Binary::add<Opm::C10<Scalar>>();
        Binary::FluidSystem::setInteractionCoefficients({0.0411});
        Binary::cpTable = {Opm::C1<Scalar>::idealGasHeatCapacityPolynomial(),
                           Opm::C10<Scalar>::idealGasHeatCapacityPolynomial()};
        Ternary::FluidSystem::init();
        Ternary::add<Opm::SimpleCO2<Scalar>>();
        Ternary::add<Opm::C1<Scalar>>();
        Ternary::add<Opm::C10<Scalar>>();
        Ternary::FluidSystem::setInteractionCoefficients({0.0, 0.0, 0.0411});
        Ternary::cpTable = {Opm::SimpleCO2<Scalar>::idealGasHeatCapacityPolynomial(),
                            Opm::C1<Scalar>::idealGasHeatCapacityPolynomial(),
                            Opm::C10<Scalar>::idealGasHeatCapacityPolynomial()};
    }
};

BOOST_GLOBAL_FIXTURE(Components);

constexpr std::array<double, 2> binaryZ = {0.5, 0.5};
constexpr std::array<double, 3> ternaryZ = {0.1, 0.3, 0.6};

} // namespace

BOOST_AUTO_TEST_SUITE(ColdStart)

BOOST_AUTO_TEST_CASE(OneOrTwoIsothermalFlashes)
{
    // From a state that carries neither a split nor a label (L = -1), the
    // combined stage starts from the feed as one phase: a single-phase answer
    // takes one isothermal flash (with its stability test), a two-phase answer
    // two (the stability test where the one phase lands, then the flash that
    // verifies the split). The answers are those of the tight bracket search.
    auto& statistics = Opm::FlashStatistics::get();
    int twoPhaseAnswers = 0;
    int onePhaseAnswers = 0;
    for (const double p : {20e5, 100e5, 181e5, 260e5}) {
        for (const double h : {-30000., -20000., -10000., -2000., 8000., 20000.}) {
            Binary::State reference = Binary::coldState(p, 425., binaryZ);
            if (!Binary::PhFlash::solve(reference, h, Binary::tightConfig(),
                                        PTFlashMethod::SsiNewton, tightPtTolerance, region)) {
                continue; // h outside the interval
            }
            BOOST_TEST_CONTEXT(p << " Pa, h = " << h) {
                auto fs = Binary::coldState(p, 425., binaryZ);
                statistics.reset();
                BOOST_REQUIRE(Binary::PhFlash::solve(fs, h, Binary::config(),
                                                     PTFlashMethod::SsiNewton, ptTolerance, region));
                BOOST_CHECK_SMALL(Binary::T(fs) - Binary::T(reference), 1e-6);
                BOOST_CHECK_EQUAL(Binary::twoPhase(fs), Binary::twoPhase(reference));
                BOOST_CHECK_LE(statistics.phEvaluations, Binary::twoPhase(fs) ? 2 : 1);
                (Binary::twoPhase(fs) ? twoPhaseAnswers : onePhaseAnswers) += 1;
            }
        }
    }
    BOOST_CHECK_GT(twoPhaseAnswers, 3);
    BOOST_CHECK_GT(onePhaseAnswers, 3);
}

BOOST_AUTO_TEST_CASE(ColdStartSwitchedOff)
{
    // coldStart = false: fs6-comb's path (the Newton stage on T); the same
    // answer with more isothermal flashes.
    constexpr double p = 100e5;
    constexpr double h = -10000.;
    auto cfg = Binary::config();
    cfg.coldStart = false;
    auto& statistics = Opm::FlashStatistics::get();
    auto fs = Binary::coldState(p, 425., binaryZ);
    statistics.reset();
    BOOST_REQUIRE(Binary::PhFlash::solve(fs, h, cfg, PTFlashMethod::SsiNewton, ptTolerance,
                                         region));
    BOOST_CHECK_GT(statistics.phEvaluations, 2);
    BOOST_CHECK_SMALL(Binary::T(fs) - Binary::T(Binary::reference(p, h, binaryZ)), 1e-6);
}

BOOST_AUTO_TEST_SUITE_END()

BOOST_AUTO_TEST_SUITE(AnalyticJacobian)

BOOST_AUTO_TEST_CASE(SameAnswerAsAD)
{
    // Carried two-phase states solved with the analytic Jacobian and with the
    // AD one: the same equations, the same answer, within 1e-8 K of each
    // other and 1e-6 K of the tight bracket search.
    int twoPhaseTargets = 0;
    for (const double p : {30e5, 80e5, 150e5}) {
        for (const double Tstar : {300., 340., 380.}) {
            const auto target = Ternary::carriedState(p, Tstar, ternaryZ);
            if (!Ternary::twoPhase(target)) {
                continue;
            }
            ++twoPhaseTargets;
            BOOST_TEST_CONTEXT(p << " Pa, " << Tstar << " K") {
                const double h = Ternary::enthalpy(target);
                std::array<double, 2> T{};
                for (const bool analytic : {true, false}) {
                    auto cfg = Ternary::config();
                    cfg.analyticSplit = analytic;
                    auto fs = Ternary::carriedState(p, Tstar + 3.0, ternaryZ);
                    BOOST_REQUIRE(Ternary::PhFlash::solve(fs, h, cfg, PTFlashMethod::SsiNewton,
                                                          ptTolerance, region));
                    T[analytic] = Ternary::T(fs);
                }
                BOOST_CHECK_SMALL(T[1] - T[0], 1e-8);
                BOOST_CHECK_SMALL(T[1] - Ternary::T(Ternary::reference(p, h, ternaryZ)), 1e-6);
            }
        }
    }
    BOOST_CHECK_GT(twoPhaseTargets, 3);
}

BOOST_AUTO_TEST_SUITE_END()

BOOST_AUTO_TEST_SUITE(OneComponent)

constexpr std::array<double, 3> pureCO2 = {1.0, 0.0, 0.0};

BOOST_AUTO_TEST_CASE(SaturatedCO2)
{
    // Pure CO2 at 60 bar between its saturated liquid and vapour enthalpies:
    // the answer is the saturation temperature, where the isothermal flash
    // jumps from the liquid to the vapour, with the vapour fraction of the
    // lever rule. Without the branch the search over T has no answer.
    constexpr double p = 60e5;
    const auto cfg = Ternary::config();
    for (const double h : {-10000., -8000., -6000.}) {
        BOOST_TEST_CONTEXT("h = " << h) {
            auto fs = Ternary::coldState(p, 425., pureCO2);
            BOOST_REQUIRE(Ternary::PhFlash::solve(fs, h, cfg, PTFlashMethod::SsiNewton,
                                                  ptTolerance, region));
            BOOST_REQUIRE(Ternary::twoPhase(fs));
            const double Ts = Ternary::T(fs);
            BOOST_CHECK_SMALL(Ternary::enthalpy(fs) - h, 1e-6);
            const auto below = Ternary::carriedState(p, Ts - 1e-6, pureCO2);
            const auto above = Ternary::carriedState(p, Ts + 1e-6, pureCO2);
            BOOST_CHECK_LT(Ternary::enthalpy(below), h);
            BOOST_CHECK_GT(Ternary::enthalpy(above), h);
            // the lever rule on the enthalpies at the jump
            const double hL = Ternary::enthalpy(below);
            const double hV = Ternary::enthalpy(above);
            BOOST_CHECK_SMALL(Ternary::L(fs) - (hV - h) / (hV - hL), 1e-5);

            auto off = cfg;
            off.pureComponent = false;
            auto without = Ternary::coldState(p, 425., pureCO2);
            BOOST_CHECK(!Ternary::PhFlash::solve(without, h, off, PTFlashMethod::SsiNewton,
                                                 ptTolerance, region));
        }
    }
}

BOOST_AUTO_TEST_CASE(SinglePhaseAndSupercriticalCO2)
{
    // Outside the two-phase region, and above the critical pressure, the
    // other stages solve pure CO2 as before.
    const auto cfg = Ternary::config();
    for (const auto& [p, Tstar] : std::vector<std::pair<double, double>>{
             {60e5, 280.}, {60e5, 320.}, {100e5, 300.}, {100e5, 330.}}) {
        BOOST_TEST_CONTEXT(p << " Pa, " << Tstar << " K") {
            const double h = Ternary::enthalpy(Ternary::carriedState(p, Tstar, pureCO2));
            auto fs = Ternary::coldState(p, 425., pureCO2);
            BOOST_REQUIRE(Ternary::PhFlash::solve(fs, h, cfg, PTFlashMethod::SsiNewton,
                                                  ptTolerance, region));
            BOOST_CHECK(!Ternary::twoPhase(fs));
            BOOST_CHECK_SMALL(Ternary::T(fs) - Tstar, 1e-6);
        }
    }
}

BOOST_AUTO_TEST_CASE(NearlyPureCO2)
{
    // CO2 with 1e-6 of methane at 60 bar: the two-phase band is about 1e-4 K
    // wide, and an enthalpy inside it is solved by the combined stage from
    // the saturation state of CO2, to a residual far below the acceptance.
    constexpr double p = 60e5;
    constexpr std::array<double, 3> z = {1.0 - 1e-6, 1e-6, 0.0};
    for (const double h : {-10000., -8000., -6000.}) {
        BOOST_TEST_CONTEXT("h = " << h) {
            auto fs = Ternary::coldState(p, 425., z);
            BOOST_REQUIRE(Ternary::PhFlash::solve(fs, h, Ternary::config(),
                                                  PTFlashMethod::SsiNewton, ptTolerance, region));
            BOOST_CHECK(Ternary::twoPhase(fs));
            BOOST_CHECK_SMALL(Ternary::enthalpy(fs) - h, 1e-2);
        }
    }
}

BOOST_AUTO_TEST_SUITE_END()

BOOST_AUTO_TEST_SUITE(Sensitivities)

namespace {

// The answer at (p, h, z), from the answer next to it.
template <class F>
typename F::State solveFrom(const typename F::State& start, const double p, const double h,
                            const std::array<double, F::FluidSystem::numComponents>& z)
{
    auto fs = start;
    fs.setPressure(F::FluidSystem::oilPhaseIdx, p);
    fs.setPressure(F::FluidSystem::gasPhaseIdx, p);
    for (int c = 0; c < F::FluidSystem::numComponents; ++c) {
        fs.setMoleFraction(c, z[c]);
    }
    BOOST_REQUIRE(F::PhFlash::solve(fs, h, F::config(), PTFlashMethod::SsiNewton,
                                    tightPtTolerance, region));
    return fs;
}

// Central differences of T and L against the sensitivities at (p, h, z).
template <class F>
void checkAgainstDifferences(const double p, const double Tstar,
                             const std::array<double, F::FluidSystem::numComponents>& z,
                             const bool twoPhase)
{
    constexpr int n = F::FluidSystem::numComponents;
    const auto start = F::carriedState(p, Tstar, z);
    const double h = F::enthalpy(start);
    const auto answer = solveFrom<F>(start, p, h, z);
    BOOST_REQUIRE_EQUAL(F::twoPhase(answer), twoPhase);
    const auto s = F::PhFlash::sensitivities(answer, F::config(), region);
    BOOST_REQUIRE(s.has_value());

    auto check = [](const double analytic, const double difference, const char* what) {
        BOOST_TEST_CONTEXT(what << ": analytic " << analytic << ", difference " << difference) {
            BOOST_CHECK_SMALL(analytic - difference,
                              1e-4 * std::max(std::abs(difference), std::abs(analytic)) + 1e-12);
        }
    };
    constexpr double dh = 0.5;
    const auto hUp = solveFrom<F>(answer, p, h + dh, z);
    const auto hDown = solveFrom<F>(answer, p, h - dh, z);
    check(s->dTdh, (F::T(hUp) - F::T(hDown)) / (2 * dh), "dT/dh");
    check(s->dLdh, (F::L(hUp) - F::L(hDown)) / (2 * dh), "dL/dh");

    const double dp = 1e-4 * p;
    const auto pUp = solveFrom<F>(answer, p + dp, h, z);
    const auto pDown = solveFrom<F>(answer, p - dp, h, z);
    check(s->dTdp, (F::T(pUp) - F::T(pDown)) / (2 * dp), "dT/dp");
    check(s->dLdp, (F::L(pUp) - F::L(pDown)) / (2 * dp), "dL/dp");

    if (!twoPhase) {
        BOOST_CHECK_EQUAL(s->dLdh, 0.0);
        BOOST_CHECK_EQUAL(s->dLdp, 0.0);
    }
    constexpr double dz = 1e-5;
    for (int c = 0; c + 1 < n; ++c) {
        if (!(z[c] > 0.0)) {
            continue;
        }
        auto up = z;
        auto down = z;
        up[c] += dz;
        up[n - 1] -= dz;
        down[c] -= dz;
        down[n - 1] += dz;
        const auto zUp = solveFrom<F>(answer, p, h, up);
        const auto zDown = solveFrom<F>(answer, p, h, down);
        check(s->dTdz[c], (F::T(zUp) - F::T(zDown)) / (2 * dz), "dT/dz");
        check(s->dLdz[c], (F::L(zUp) - F::L(zDown)) / (2 * dz), "dL/dz");
    }
}

} // namespace

BOOST_AUTO_TEST_CASE(TwoPhases)
{
    checkAgainstDifferences<Ternary>(80e5, 340., ternaryZ, true);
    checkAgainstDifferences<Binary>(100e5, 350., binaryZ, true);
}

BOOST_AUTO_TEST_CASE(OnePhase)
{
    // a liquid and a vapour: dL = 0, dT/dh = 1/c_p
    checkAgainstDifferences<Binary>(300e5, 300., binaryZ, false);
    checkAgainstDifferences<Binary>(5e5, 550., binaryZ, false);
}

BOOST_AUTO_TEST_CASE(OneComponentLimit)
{
    // Pure CO2 at saturation: the enthalpy moves the vapour fraction, not the
    // temperature (dT/dh = 0), and the pressure moves the temperature along
    // the saturation line.
    constexpr double p = 60e5;
    constexpr std::array<double, 3> z = {1.0, 0.0, 0.0};
    constexpr double h = -8000.;
    auto answer = Ternary::coldState(p, 425., z);
    BOOST_REQUIRE(Ternary::PhFlash::solve(answer, h, Ternary::config(), PTFlashMethod::SsiNewton,
                                          ptTolerance, region));
    BOOST_REQUIRE(Ternary::twoPhase(answer));
    const auto s = Ternary::PhFlash::sensitivities(answer, Ternary::config(), region);
    BOOST_REQUIRE(s.has_value());
    BOOST_CHECK_EQUAL(s->dTdh, 0.0);
    constexpr double dh = 10.;
    const auto hUp = solveFrom<Ternary>(answer, p, h + dh, z);
    const auto hDown = solveFrom<Ternary>(answer, p, h - dh, z);
    BOOST_CHECK_SMALL(Ternary::T(hUp) - Ternary::T(hDown), 1e-9);
    BOOST_CHECK_SMALL(s->dLdh - (Ternary::L(hUp) - Ternary::L(hDown)) / (2 * dh),
                      1e-6 * std::abs(s->dLdh));
    const double dp = 1e-4 * p;
    const auto pUp = solveFrom<Ternary>(answer, p + dp, h, z);
    const auto pDown = solveFrom<Ternary>(answer, p - dp, h, z);
    const double dTdp = (Ternary::T(pUp) - Ternary::T(pDown)) / (2 * dp);
    const double dLdp = (Ternary::L(pUp) - Ternary::L(pDown)) / (2 * dp);
    BOOST_CHECK_SMALL(s->dTdp - dTdp, 1e-4 * std::abs(dTdp));
    BOOST_CHECK_SMALL(s->dLdp - dLdp, 1e-4 * std::abs(dLdp));
}

BOOST_AUTO_TEST_SUITE_END()
