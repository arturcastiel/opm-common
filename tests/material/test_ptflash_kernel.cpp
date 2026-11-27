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
 * \brief The P-T flash kernel (PTFlashKernel.hpp) against
 *        PTFlash::flash_solve_scalar() and PTFlash::solve() on the same
 *        states.
 *
 * The kernel is a second implementation of the isothermal flash (flash
 * first, extrapolated stability trials, a Newton in the Gibbs energy) on
 * fixed-size arrays. Its answers are PTFlash's to the solver tolerance:
 * the same phase state, and L, x and y within 1e-6 where both split.
 *
 * Fluids: the ternary CO2/C1/nC10 (F2) with every two-phase method, cold
 * and warm starts; C1/nC20 with volume shifts (H1); and the SPE5 oil of
 * the dense-map benchmark near its critical point. The derivative pass
 * against PTFlash::solve() on Evaluations.
 */
#include "config.h"

#define BOOST_TEST_MODULE PTFlashKernel
#include <boost/test/unit_test.hpp>

#include <opm/common/Exceptions.hpp>
#include <opm/material/constraintsolvers/PTFlash.hpp>
#include <opm/material/constraintsolvers/PTFlashKernel.hpp>
#include <opm/material/constraintsolvers/PTFlashKernelHost.hpp>
#include <opm/material/constraintsolvers/PTFlashMethod.hpp>
#include <opm/material/densead/Evaluation.hpp>
#include <opm/material/fluidstates/CompositionalFluidState.hpp>
#include <opm/material/fluidsystems/GenericOilGasWaterFluidSystem.hpp>

#include "flashTestFixtures.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <exception>
#include <vector>

namespace {

namespace K = Opm::PTFlashKernel;

// Both converge the fugacity residual to 1e-8 by different iterations.
constexpr double tolerance = 1e-6;
// The derivatives at the two answers: near the critical point of the SPE5
// oil, L differs by 1.5e-7 and dL/dz by 1.3e-6 relative.
constexpr double derivativeTolerance = 1e-5;
constexpr unsigned eosRegion = 0;

template <class FluidSystem>
struct Answer
{
    bool ok = false;
    bool single = false;
    double L = 0;
    std::array<double, FluidSystem::numComponents> x{};
    std::array<double, FluidSystem::numComponents> y{};
    std::array<double, FluidSystem::numComponents> K{};
};

//! PTFlash::flash_solve_scalar() from (K, L).
template <class FluidSystem>
Answer<FluidSystem> ptflash(double p, double T,
                            const std::array<double, FluidSystem::numComponents>& z,
                            const std::array<double, FluidSystem::numComponents>& K0, double L0,
                            Opm::PTFlashMethod method)
{
    constexpr int N = FluidSystem::numComponents;
    Opm::CompositionalFluidState<double, FluidSystem> fs;
    for (unsigned ph = 0; ph < FluidSystem::numPhases; ++ph) {
        fs.setPressure(ph, p);
    }
    fs.setTemperature(T);
    for (int c = 0; c < N; ++c) {
        fs.setMoleFraction(c, z[c]);
        fs.setKvalue(c, K0[c]);
    }
    fs.setLvalue(L0);
    Answer<FluidSystem> a;
    try {
        a.single = Opm::PTFlash<double, FluidSystem>::flash_solve_scalar(fs, method, 1e-8, eosRegion, 0);
        a.ok = std::isfinite(fs.L());
    }
    catch (const std::exception&) {
        a.ok = false;
    }
    a.L = fs.L();
    for (int c = 0; c < N; ++c) {
        a.x[c] = fs.moleFraction(FluidSystem::oilPhaseIdx, c);
        a.y[c] = fs.moleFraction(FluidSystem::gasPhaseIdx, c);
        a.K[c] = fs.K(c);
    }
    return a;
}

template <class FluidSystem>
std::array<double, FluidSystem::numComponents> wilson(double p, double T)
{
    const auto params = K::makeParameters<double, FluidSystem>(eosRegion);
    std::array<double, FluidSystem::numComponents> K0;
    for (int c = 0; c < FluidSystem::numComponents; ++c) {
        K0[c] = K::wilsonK(params, p, T, c);
    }
    return K0;
}

/*!
 * The kernel on the same input as PTFlash; checks that it succeeds where
 * PTFlash does, with the same phase state and, for a split, the same
 * answer to the tolerance. Returns the kernel's answer.
 */
template <class FluidSystem>
Answer<FluidSystem> checkState(double p, double T,
                               const std::array<double, FluidSystem::numComponents>& z,
                               const std::array<double, FluidSystem::numComponents>& K0, double L0,
                               Opm::PTFlashMethod method)
{
    constexpr int N = FluidSystem::numComponents;
    const auto reference = ptflash<FluidSystem>(p, T, z, K0, L0, method);

    const auto params = K::makeParameters<double, FluidSystem>(eosRegion);
    K::Vec<double, N> zk, k0;
    for (int c = 0; c < N; ++c) {
        zk[c] = z[c];
        k0[c] = K0[c];
    }
    K::Settings<double> settings;
    settings.method = K::methodFrom(method);
    settings.tolerance = 1e-8;
    const auto kernel = K::flash(params, p, T, zk, k0, L0, settings);

    const bool kernel_ok = kernel.status == K::Status::ok && std::isfinite(kernel.L);
    BOOST_TEST_CONTEXT("p = " << p << " Pa, T = " << T << " K, L0 = " << L0 << ", method "
                              << static_cast<int>(method) << ", kernel status "
                              << static_cast<int>(kernel.status))
    {
        if (reference.ok) {
            BOOST_CHECK(kernel_ok);
        }
        if (kernel_ok && reference.ok) {
            BOOST_CHECK_EQUAL(kernel.singlePhase, reference.single);
            if (kernel.singlePhase && reference.single) {
                // the single-phase label
                BOOST_CHECK_EQUAL(kernel.L, reference.L);
            }
            if (!kernel.singlePhase && !reference.single) {
                BOOST_CHECK_SMALL(kernel.L - reference.L, tolerance);
                for (int c = 0; c < N; ++c) {
                    BOOST_CHECK_SMALL(kernel.x[c] - reference.x[c], tolerance);
                    BOOST_CHECK_SMALL(kernel.y[c] - reference.y[c], tolerance);
                }
            }
        }
    }
    Answer<FluidSystem> a;
    a.ok = kernel_ok;
    a.single = kernel.singlePhase;
    a.L = kernel.L;
    for (int c = 0; c < N; ++c) {
        a.x[c] = kernel.x[c];
        a.y[c] = kernel.y[c];
        a.K[c] = kernel.singlePhase ? K0[c] : kernel.y[c] / kernel.x[c];
    }
    return a;
}

/*!
 * PTFlash::solve() on Evaluations with p and z_0 .. z_{N-2} as variables
 * (z_{N-1} = 1 - the others) against the kernel's derivative pass in the
 * same directions; returns whether the state is two-phase in both.
 */
template <class FluidSystem>
bool checkDerivatives(double p, double T, const std::array<double, FluidSystem::numComponents>& z)
{
    constexpr int N = FluidSystem::numComponents;
    using Eval = Opm::DenseAd::Evaluation<double, N>;
    Opm::CompositionalFluidState<Eval, FluidSystem> fs;
    const Eval pe = Eval::createVariable(p, 0);
    for (unsigned ph = 0; ph < FluidSystem::numPhases; ++ph) {
        fs.setPressure(ph, pe);
    }
    fs.setTemperature(Eval(T));
    Eval last = 1.0;
    for (int c = 0; c < N - 1; ++c) {
        const Eval zc = Eval::createVariable(z[c], c + 1);
        fs.setMoleFraction(c, zc);
        last -= zc;
    }
    fs.setMoleFraction(N - 1, last);
    K::Vec<double, N> zk, k0;
    for (int c = 0; c < N; ++c) {
        fs.setKvalue(c, fs.wilsonK_(c, eosRegion));
        zk[c] = Opm::getValue(fs.moleFraction(c));
        k0[c] = Opm::getValue(fs.K(c));
    }
    fs.setLvalue(-1.0);
    bool single = false;
    bool ok = true;
    try {
        single = Opm::PTFlash<double, FluidSystem>::solve(fs, Opm::PTFlashMethod::SsiNewton, 1e-8, eosRegion, 0);
    }
    catch (const std::exception&) {
        ok = false;
    }

    K::Vec<K::Vec<double, N + 1>, N> directions;
    for (int k = 0; k < N; ++k) {
        directions[k] = K::filled<double, N + 1>(0.0);
    }
    directions[0][0] = 1.0;
    for (int c = 0; c < N - 1; ++c) {
        directions[c + 1][1 + c] = 1.0;
        directions[c + 1][N] = -1.0;
    }
    K::Vec<K::Vec<double, N>, 2 * N + 1> derivatives;
    const auto params = K::makeParameters<double, FluidSystem>(eosRegion);
    const auto kernel = K::flash(params, p, T, zk, k0, -1.0, K::Settings<double>{}, directions, derivatives);

    BOOST_TEST_CONTEXT("derivatives at p = " << p << " Pa, T = " << T << " K")
    {
        if (ok) {
            BOOST_CHECK(kernel.status == K::Status::ok);
        }
        if (!ok || kernel.status != K::Status::ok) {
            return false;
        }
        BOOST_CHECK_EQUAL(kernel.singlePhase, single);
        if (kernel.singlePhase || single) {
            return false;
        }
        BOOST_CHECK_SMALL(kernel.L - Opm::getValue(fs.L()), tolerance);
        const auto close = [](double a, double b) {
            return std::abs(a - b) <= derivativeTolerance * std::max(1.0, std::abs(b));
        };
        const auto check = [&](double kernel_d, double reference_d, int row, int k) {
            BOOST_CHECK_MESSAGE(close(kernel_d, reference_d),
                                "row " << row << ", direction " << k << ": kernel " << kernel_d
                                       << ", PTFlash " << reference_d);
        };
        for (int k = 0; k < N; ++k) {
            check(derivatives[2 * N][k], fs.L().derivative(k), 2 * N, k);
            for (int c = 0; c < N; ++c) {
                check(derivatives[c][k], fs.moleFraction(FluidSystem::oilPhaseIdx, c).derivative(k), c, k);
                check(derivatives[N + c][k], fs.moleFraction(FluidSystem::gasPhaseIdx, c).derivative(k), N + c, k);
            }
        }
    }
    return true;
}

// The SPE5 oil of bench/olav.cpp (MultiComponentFlash.jl's benchmark fluid).
using Spe5 = Opm::GenericOilGasWaterFluidSystem<double, 6, false>;

void registerSpe5()
{
    const double psi = 6.894757293168360e+03;
    const double rankine = 0.555555555555556;
    const std::array<const char*, 6> names{"C1", "C3", "C6", "C10", "C15", "C20"};
    const std::array<double, 6> tcR{343, 665.7, 913.4, 1111.8, 1270.0, 1380.0};
    const std::array<double, 6> pcPsi{667.8, 616.3, 436.9, 304.0, 200.0, 162.0};
    const std::array<double, 6> mw{16.040, 44.100, 86.180, 142.290, 206.000, 282.000};
    const std::array<double, 6> acc{0.0130, 0.1524, 0.3007, 0.4885, 0.6500, 0.8500};
    const std::array<double, 6> zc{0.290, 0.277, 0.264, 0.257, 0.245, 0.235};
    Spe5::init();
    for (int i = 0; i < 6; ++i) {
        const double tc = tcR[i] * rankine;
        const double pc = pcPsi[i] * psi;
        const double vc = zc[i] * 8.314 * tc / pc * 1e3;
        Spe5::addComponent(typename Spe5::ComponentParam{names[i], mw[i], tc, pc, vc, acc[i]});
    }
    std::array<std::array<double, 6>, 6> k{};
    k[0][4] = k[4][0] = 0.05;
    k[0][5] = k[5][0] = 0.05;
    k[1][4] = k[4][1] = 0.005;
    k[1][5] = k[5][1] = 0.005;
    std::vector<double> bic;
    for (int row = 1; row < 6; ++row) {
        for (int col = 0; col < row; ++col) {
            bic.push_back(k[row][col]);
        }
    }
    Spe5::setInteractionCoefficients(std::move(bic));
}

// The grid of bench/olav.cpp with 1000 points per axis.
double spe5P(int ip)
{
    return 1e5 + (4e7 - 1e5) * ip / 999;
}

double spe5T(int it)
{
    return 280.0 + 420.0 * it / 999;
}

const std::array<double, 6> spe5Z{0.5, 0.03, 0.07, 0.20, 0.15, 0.05};

struct Components
{
    Components()
    {
        Opm::FlashTest::registerF2Components<double>();
        Opm::FlashTest::registerH1Components<double>();
        registerSpe5();
    }
};

} // namespace

BOOST_GLOBAL_FIXTURE(Components);

BOOST_AUTO_TEST_CASE(ParametersOfTheRegion)
{
    using FS = Opm::FlashTest::H1FluidSystem<double>;
    const auto params = K::makeParameters<double, FS>(eosRegion);
    BOOST_CHECK(params.eos == K::Eos::PR);
    for (int c = 0; c < FS::numComponents; ++c) {
        BOOST_CHECK_EQUAL(params.criticalTemperature[c], FS::criticalTemperature(c, eosRegion));
        BOOST_CHECK_EQUAL(params.criticalPressure[c], FS::criticalPressure(c, eosRegion));
        BOOST_CHECK_EQUAL(params.acentricFactor[c], FS::acentricFactor(c, eosRegion));
        BOOST_CHECK_EQUAL(params.volumeShift[c], FS::volumeShift(c, eosRegion));
        for (int d = 0; d < FS::numComponents; ++d) {
            BOOST_CHECK_EQUAL(params.interaction[c][d], c == d ? 0.0 : FS::interactionCoefficient(c, d, eosRegion));
        }
    }
    // The fixture's volume shifts reach the kernel.
    bool shifted = false;
    for (int c = 0; c < FS::numComponents; ++c) {
        shifted = shifted || params.volumeShift[c] != 0.0;
    }
    BOOST_CHECK(shifted);
}

BOOST_AUTO_TEST_CASE(TernaryEveryMethodColdAndWarm)
{
    using FS = Opm::FlashTest::F2FluidSystem<double>;
    const auto& z = Opm::FlashTest::f2Z;
    int two_phase = 0;
    for (const auto method : {Opm::PTFlashMethod::SsiNewton, Opm::PTFlashMethod::Ssi,
                              Opm::PTFlashMethod::Newton}) {
        for (const double p : {5e5, 10e5, 30e5, 60e5, 100e5}) {
            for (const double T : {250., 300., 350., 450.}) {
                const auto cold = checkState<FS>(p, T, z, wilson<FS>(p, T), -1.0, method);
                two_phase += cold.ok && !cold.single;
                // A warm start from the answer at a nearby state, as the
                // simulator's next Newton iteration.
                if (cold.ok && !cold.single) {
                    checkState<FS>(p * 1.02, T + 1.0, z, cold.K, cold.L, method);
                }
            }
        }
    }
    BOOST_CHECK_GT(two_phase, 0);
}

BOOST_AUTO_TEST_CASE(VolumeShiftedBinary)
{
    using FS = Opm::FlashTest::H1FluidSystem<double>;
    const auto& z = Opm::FlashTest::h1Z;
    for (const double T : {250., 270., 290., 300., 400., 600.}) {
        for (const double p : {Opm::FlashTest::h1Pressure, 150e5}) {
            checkState<FS>(p, T, z, wilson<FS>(p, T), -1.0, Opm::PTFlashMethod::SsiNewton);
        }
    }
}

BOOST_AUTO_TEST_CASE(Spe5NearCritical)
{
    // (ip, it): ordinary states, and two-phase states near the critical
    // point where the kernel's Gibbs-energy Newton gives up and the Newton
    // in (x, y, L) finishes.
    const std::vector<std::array<int, 2>> states{
        {0, 0}, {100, 500}, {500, 500}, {999, 999}, {250, 700}, {205, 857}, // ordinary
        {198, 860}, {214, 854}, {243, 828}, {252, 815}};                    // Newton fallback
    for (const auto& [ip, it] : states) {
        const double p = spe5P(ip);
        const double T = spe5T(it);
        checkState<Spe5>(p, T, spe5Z, wilson<Spe5>(p, T), -1.0, Opm::PTFlashMethod::SsiNewton);
    }

    // Without the composition Newton, a state that needs it is handed back,
    // and one that does not is flashed as before.
    const auto params = K::makeParameters<double, Spe5>(eosRegion);
    K::Settings<double> without;
    without.compositionNewton = false;
    K::Vec<double, 6> zk;
    for (int c = 0; c < 6; ++c) {
        zk[c] = spe5Z[c];
    }
    const auto flashWith = [&](int ip, int it, const K::Settings<double>& settings) {
        const double pi = spe5P(ip);
        const double Ti = spe5T(it);
        K::Vec<double, 6> k0;
        for (int c = 0; c < 6; ++c) {
            k0[c] = K::wilsonK(params, pi, Ti, c);
        }
        return K::flash(params, pi, Ti, zk, k0, -1.0, settings);
    };
    BOOST_CHECK(flashWith(198, 860, without).status == K::Status::compositionNewtonNeeded);
    const auto ordinary = flashWith(100, 500, without);
    const auto full = flashWith(100, 500, K::Settings<double>{});
    BOOST_CHECK(ordinary.status == K::Status::ok);
    BOOST_CHECK_EQUAL(ordinary.L, full.L);
}

BOOST_AUTO_TEST_CASE(Spe5CoarseMap)
{
    // A 40 x 40 version of the dense map: the kernel succeeds where PTFlash
    // does, with the same phase state, and both split many states.
    int two_phase = 0;
    for (int ip = 0; ip < 40; ++ip) {
        for (int it = 0; it < 40; ++it) {
            const double p = 1e5 + (4e7 - 1e5) * ip / 39;
            const double T = 280.0 + 420.0 * it / 39;
            const auto a = checkState<Spe5>(p, T, spe5Z, wilson<Spe5>(p, T), -1.0, Opm::PTFlashMethod::SsiNewton);
            two_phase += a.ok && !a.single;
        }
    }
    BOOST_CHECK_GT(two_phase, 400);
}

BOOST_AUTO_TEST_CASE(DerivativesAgainstSolve)
{
    using F2 = Opm::FlashTest::F2FluidSystem<double>;
    int two_phase = 0;
    for (const double p : {5e5, 10e5, 30e5, 60e5}) {
        for (const double T : {250., 300., 350.}) {
            two_phase += checkDerivatives<F2>(p, T, Opm::FlashTest::f2Z);
        }
    }
    using H1 = Opm::FlashTest::H1FluidSystem<double>;
    for (const double T : {250., 280., 300.}) {
        two_phase += checkDerivatives<H1>(Opm::FlashTest::h1Pressure, T, Opm::FlashTest::h1Z);
    }
    for (const auto& [ip, it] : std::vector<std::array<int, 2>>{{100, 500}, {500, 500}, {205, 857}, {214, 854}}) {
        two_phase += checkDerivatives<Spe5>(spe5P(ip), spe5T(it), spe5Z);
    }
    BOOST_CHECK_GT(two_phase, 3);
}

BOOST_AUTO_TEST_CASE(StagesGiveTheFlash)
{
    // The cold flash run in the stages a batch of states uses (flash first,
    // the feed's stable root, the two trials, the verdict, the rest of the
    // flash) gives flash()'s answer bit for bit.
    namespace D = K::detail;
    const auto params = K::makeParameters<double, Spe5>(eosRegion);
    K::Vec<double, 6> z;
    for (int c = 0; c < 6; ++c) {
        z[c] = spe5Z[c];
    }
    int staged = 0;
    for (int ip = 0; ip < 30; ++ip) {
        for (int it = 0; it < 30; ++it) {
            const double p = 1e5 + (4e7 - 1e5) * ip / 29;
            const double T = 280.0 + 420.0 * it / 29;
            K::Vec<double, 6> k0;
            for (int c = 0; c < 6; ++c) {
                k0[c] = K::wilsonK(params, p, T, c);
            }
            const auto full = K::flash(params, p, T, z, k0, -1.0, K::Settings<double>{});

            K::Answer<double, 6> a;
            a.K = k0;
            a.L = -1.0;
            D::Context<double, 6> ctx{params, {}, k0, K::Method::SsiNewton, 1e-8, true, a.counters};
            BOOST_REQUIRE(D::makePure(params, p, T, ctx.pure) == K::Status::ok);
            D::Phases<double, 6> s;
            for (int phase = 0; phase < 2; ++phase) {
                s.x[phase] = K::filled<double, 6>(0.);
                s.phi[phase] = K::filled<double, 6>(0.);
            }
            bool accepted = false;
            a.status = D::flashFirst(ctx, a.K, a.L, s, z, accepted);
            if (a.status == K::Status::ok && !accepted) {
                ++staged;
                ++a.counters.stabilityTests;
                D::FeedRoot<double> root;
                K::Vec<double, 6> reference;
                BOOST_REQUIRE(D::feedStableRoot(ctx.pure, z, root, reference) == K::Status::ok);
                bool trivial[2] = {false, false};
                K::Vec<double, 6> trialK[2] = {a.K, a.K};
                K::Vec<double, 6> composition[2];
                double sum[2] = {0, 0};
                for (int vapour = 1; vapour >= 0; --vapour) {
                    BOOST_REQUIRE(D::checkStability(ctx.pure, a.counters, trivial[vapour], trialK[vapour],
                                                    composition[vapour], sum[vapour], z, vapour == 1, reference)
                                  == K::Status::ok);
                }
                D::stabilityVerdict(trivial[1], sum[1], composition[1], trivial[0], sum[0], composition[0],
                                    a.singlePhase, a.K, s, z);
                a.status = D::flashScalarAfterStability(ctx, z, a.K, a.L, s, a.singlePhase, true, false, &root);
            }
            BOOST_TEST_CONTEXT("p = " << p << " Pa, T = " << T << " K")
            {
                BOOST_CHECK(a.status == full.status);
                BOOST_CHECK_EQUAL(a.singlePhase, full.singlePhase);
                BOOST_CHECK_EQUAL(a.L, full.L);
                for (int c = 0; c < 6; ++c) {
                    BOOST_CHECK_EQUAL(s.x[D::liquid][c], full.x[c]);
                    BOOST_CHECK_EQUAL(s.x[D::vapour][c], full.y[c]);
                }
                BOOST_CHECK_EQUAL(a.counters.stabilityIterations, full.counters.stabilityIterations);
            }
        }
    }
    BOOST_CHECK_GT(staged, 300);
}

namespace {

//! PTFlash::solve() and the kernel's Solver::solve() on the same state with
//! p and z_0 .. z_{N-2} as variables; returns whether both split it.
template <class FluidSystem>
bool checkSolver(double p, double T, const std::array<double, FluidSystem::numComponents>& z)
{
    constexpr int N = FluidSystem::numComponents;
    using Eval = Opm::DenseAd::Evaluation<double, N>;
    using State = Opm::CompositionalFluidState<Eval, FluidSystem>;
    const auto make = [&]() {
        State fs;
        const Eval pe = Eval::createVariable(p, 0);
        for (unsigned ph = 0; ph < FluidSystem::numPhases; ++ph) {
            fs.setPressure(ph, pe);
        }
        fs.setTemperature(Eval(T));
        Eval last = 1.0;
        for (int c = 0; c < N - 1; ++c) {
            const Eval zc = Eval::createVariable(z[c], c + 1);
            fs.setMoleFraction(c, zc);
            last -= zc;
        }
        fs.setMoleFraction(N - 1, last);
        for (int c = 0; c < N; ++c) {
            fs.setKvalue(c, fs.wilsonK_(c, eosRegion));
        }
        fs.setLvalue(-1.0);
        return fs;
    };
    State reference = make();
    State kernel = make();
    bool referenceOk = true;
    bool kernelOk = true;
    bool referenceSingle = false;
    bool kernelSingle = false;
    try {
        referenceSingle
            = Opm::PTFlash<double, FluidSystem>::solve(reference, Opm::PTFlashMethod::SsiNewton, 1e-8, eosRegion, 0);
    }
    catch (const std::exception&) {
        referenceOk = false;
    }
    try {
        kernelSingle = K::Solver<double, FluidSystem>::solve(kernel, Opm::PTFlashMethod::SsiNewton, 1e-8, eosRegion);
    }
    catch (const Opm::NumericalProblem&) {
        kernelOk = false;
    }
    BOOST_TEST_CONTEXT("solver at p = " << p << " Pa, T = " << T << " K")
    {
        if (referenceOk) {
            BOOST_CHECK(kernelOk);
        }
        if (!referenceOk || !kernelOk) {
            return false;
        }
        BOOST_CHECK_EQUAL(kernelSingle, referenceSingle);
        if (kernelSingle != referenceSingle) {
            return false;
        }
        const auto close = [](const Eval& a, const Eval& b, double value_tolerance) {
            bool ok = std::abs(a.value() - b.value()) <= value_tolerance;
            for (int k = 0; k < N; ++k) {
                ok = ok && std::abs(a.derivative(k) - b.derivative(k))
                        <= derivativeTolerance * std::max(1.0, std::abs(b.derivative(k)));
            }
            return ok;
        };
        BOOST_CHECK(close(kernel.L(), reference.L(), kernelSingle ? 0.0 : tolerance));
        for (int c = 0; c < N; ++c) {
            BOOST_CHECK(close(kernel.moleFraction(FluidSystem::oilPhaseIdx, c),
                              reference.moleFraction(FluidSystem::oilPhaseIdx, c), tolerance));
            BOOST_CHECK(close(kernel.moleFraction(FluidSystem::gasPhaseIdx, c),
                              reference.moleFraction(FluidSystem::gasPhaseIdx, c), tolerance));
            if (!kernelSingle) {
                BOOST_CHECK_SMALL(Opm::getValue(kernel.K(c)) - Opm::getValue(reference.K(c)),
                                  tolerance * std::max(1.0, Opm::getValue(reference.K(c))));
            }
        }
    }
    return !kernelSingle;
}

} // namespace

BOOST_AUTO_TEST_CASE(SolverAsPTFlash)
{
    int two_phase = 0;
    using F2 = Opm::FlashTest::F2FluidSystem<double>;
    for (const double p : {5e5, 10e5, 30e5, 60e5}) {
        for (const double T : {250., 300., 350.}) {
            two_phase += checkSolver<F2>(p, T, Opm::FlashTest::f2Z);
        }
    }
    for (const auto& [ip, it] : std::vector<std::array<int, 2>>{{0, 0}, {100, 500}, {500, 500}, {214, 854}}) {
        two_phase += checkSolver<Spe5>(spe5P(ip), spe5T(it), spe5Z);
    }
    BOOST_CHECK_GT(two_phase, 3);

    // A state the kernel does not solve is a NumericalProblem, as in PTFlash.
    using Eval = Opm::DenseAd::Evaluation<double, 6>;
    Opm::CompositionalFluidState<Eval, Spe5> fs;
    const auto setState = [&fs](double p, double T) {
        for (unsigned ph = 0; ph < Spe5::numPhases; ++ph) {
            fs.setPressure(ph, Eval::createVariable(p, 0));
        }
        fs.setTemperature(Eval(T));
        for (int c = 0; c < 6; ++c) {
            fs.setMoleFraction(c, Eval(spe5Z[c]));
            fs.setKvalue(c, fs.wilsonK_(c, eosRegion));
        }
        fs.setLvalue(-1.0);
    };
    setState(spe5P(205), spe5T(858));
    BOOST_CHECK_THROW((K::Solver<double, Spe5>::solve(fs, Opm::PTFlashMethod::SsiNewton, 1e-8, eosRegion)),
                      Opm::NumericalProblem);
    // A temperature with derivatives is outside the kernel's derivative pass.
    setState(spe5P(100), spe5T(500));
    fs.setTemperature(Eval::createVariable(spe5T(500), 1));
    BOOST_CHECK_THROW((K::Solver<double, Spe5>::solve(fs, Opm::PTFlashMethod::SsiNewton, 1e-8, eosRegion)),
                      std::invalid_argument);
}
