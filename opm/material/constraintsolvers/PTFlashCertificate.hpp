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
 * \brief The certified stability skip: a cell whose last stability test found
 *        it stable skips the next test where a bound shows that the test would
 *        find it stable again.
 *
 * Notation: the feed \f$s = (p, \mathbf z)\f$ at temperature \f$T\f$, a trial
 * composition \f$\mathbf w\f$, the feed's tangent plane
 * \f$d_i(s) = \ln z_i + \ln\varphi_i(\mathbf z, p)\f$ on the cubic root a trial
 * is measured against, and the tangent-plane distance
 *
 * \f[ tm(\mathbf w; s) = \sum_i w_i \left[\ln w_i + \ln\varphi_i(\mathbf w, p) - d_i(s)\right]. \f]
 *
 * For two feeds \f$c\f$ (the cell's last tested state) and \f$s\f$ (the new
 * state) at the same temperature, for every \f$\mathbf w\f$ of the simplex,
 *
 * \f[ tm(\mathbf w; s) \ge tm(\mathbf w; c) - \epsilon, \qquad
 *     \epsilon = \max_i \left(d_i(s) - d_i(c)\right)
 *              + \max(1, B_{max}) \left|\ln \frac{p_s}{p_c}\right|, \f]
 *
 * since \f$\sum_i w_i (d_i(s) - d_i(c)) \le \max_i (d_i(s) - d_i(c))\f$ on the
 * simplex, and \f$\partial_p \sum_i w_i \ln\varphi_i(\mathbf w, p) = (Z - 1)/p\f$
 * with \f$B < Z < 1 + B\f$ on any root of the cubic equation (the repulsive term
 * alone gives \f$Z < Z / (Z - B)\f$), \f$B \le B_{max} = \max_i B_i\f$ at the
 * larger of the two pressures. The volume translation cancels in \f$tm\f$.
 *
 * The test of \f$c\f$ ends each trial either on the feed (the trivial solution)
 * or at a stationary point whose distance is \f$m = -\ln S\f$ (\f$S\f$ the
 * trial's mole number sum). With \f$m\f$ the smaller of these, where
 * \f$m - \epsilon > \f$ marginTolerance every trial composition outside the
 * trivial basin lies above the tangent plane of \f$s\f$: the test of \f$s\f$
 * would end at \f$S < 1\f$ or at the trivial solution and find \f$s\f$ stable,
 * so the flash returns the single phase with Li's label, as after the test.
 *
 * Two things are assumed, not proven: that the stored trials found the lowest
 * non-trivial stationary point of \f$c\f$ (the test itself assumes this
 * whenever it declares a feed stable), and that the trivial basin stays convex
 * from \f$c\f$ to \f$s\f$ (where a trial collapsed onto the feed). Where both
 * trials collapsed there is no margin, and nothing is skipped. The bound holds
 * along each root branch; it is evaluated on both roots of the feed, the oil
 * root of the vapour-like trial and the gas root of the liquid-like one.
 *
 * The skip acts only inside a PTFlashCertificateScope, which a simulator opens
 * around the flash of a cell with the cell's PTFlashCertificate, and only at the
 * stability test of a cold start at equal phase pressures. The mode comes from
 * OPM_FLASH_CACHE_SKIP: off (default), certified (skip the test), check (run the
 * test anyway, keep the certificates as the skip would, and count those the
 * test contradicts). Counters go to stderr at exit where a scope was used.
 *
 * References: M.L. Michelsen, The isothermal flash problem. Part I. Stability,
 * Fluid Phase Equilib. 9 (1982) 1-19; C.P. Rasmussen, K. Krejbjerg,
 * M.L. Michelsen, K.E. Bjurstrom, Increasing the computational speed of flash
 * calculations with applications for compositional, transient simulations,
 * SPE Reservoir Eval. Eng. 9 (2006) 32-38.
 */
#ifndef OPM_PTFLASH_CERTIFICATE_HPP
#define OPM_PTFLASH_CERTIFICATE_HPP

#include <opm/material/common/MathToolbox.hpp>
#include <opm/material/eos/CubicEOS.hpp>

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>

namespace Opm {

//! How the certified stability skip acts, read once from OPM_FLASH_CACHE_SKIP.
struct PTFlashCertificateSettings
{
    enum class Mode : unsigned char { Off, Certified, Check };

    static Mode mode()
    {
        return instance_();
    }

    //! Replace the mode (tests); not while a flash runs.
    static void set(const Mode mode)
    {
        instance_() = mode;
    }

private:
    static Mode& instance_()
    {
        static Mode mode = fromEnvironment_();
        return mode;
    }

    static Mode fromEnvironment_()
    {
        const char* value = std::getenv("OPM_FLASH_CACHE_SKIP");
        if (value != nullptr && std::strcmp(value, "certified") == 0) {
            return Mode::Certified;
        }
        if (value != nullptr && std::strcmp(value, "check") == 0) {
            return Mode::Check;
        }
        return Mode::Off;
    }
};

//! Counters of the skip; printed at exit where a scope was used.
struct PTFlashCertificateCounters
{
    //! cold-start stability tests run inside a scope
    std::atomic<long> tests{0};
    //! tests skipped on a certificate (check mode: certified and run anyway)
    std::atomic<long> skipped{0};
    //! stable tests that left a certificate
    std::atomic<long> certificates{0};
    //! stable tests without a margin: both trials collapsed, or the margin is too small
    std::atomic<long> collapsed{0};
    std::atomic<long> noMargin{0};
    //! tests of a cell without a certificate, and with one too short
    std::atomic<long> uncertified{0};
    std::atomic<long> tooShort{0};
    //! check mode: certified, but the test found the feed unstable
    std::atomic<long> falseCertificates{0};
    //! cold starts at unequal phase pressures (never skipped)
    std::atomic<long> unequalPressures{0};

    static PTFlashCertificateCounters& get()
    {
        static PTFlashCertificateCounters counters;
        return counters;
    }

    ~PTFlashCertificateCounters()
    {
        if (tests + skipped == 0) {
            return;
        }
        const auto mode = PTFlashCertificateSettings::mode();
        std::fprintf(stderr,
                     "FLASHSKIP mode=%s tests=%ld skipped=%ld certificates=%ld collapsed=%ld "
                     "no_margin=%ld uncertified=%ld too_short=%ld false_certificates=%ld "
                     "unequal_pressures=%ld\n",
                     mode == PTFlashCertificateSettings::Mode::Check       ? "check"
                     : mode == PTFlashCertificateSettings::Mode::Certified ? "certified"
                                                                           : "off",
                     tests.load(), skipped.load(), certificates.load(), collapsed.load(),
                     noMargin.load(), uncertified.load(), tooShort.load(),
                     falseCertificates.load(), unequalPressures.load());
    }
};

/*!
 * \brief What a cell keeps of its last stability test that found it stable:
 *        the state, the smallest non-trivial trial distance and the feed's
 *        tangent plane on the oil and on the gas root.
 */
template <class Scalar, int numComponents>
struct PTFlashCertificate
{
    bool valid = false;
    int cellIdx = -1;
    Scalar pressure = 0;
    Scalar temperature = 0;
    Scalar margin = 0;
    std::array<std::array<Scalar, numComponents>, 2> plane{};
};

/*!
 * \brief Opens the skip for the flashes of one cell on this thread.
 *
 * Inactive (and free) where the mode is off.
 */
template <class Scalar, int numComponents>
class PTFlashCertificateScope
{
public:
    using Certificate = PTFlashCertificate<Scalar, numComponents>;

    PTFlashCertificateScope(Certificate& certificate, const int cellIdx)
        : certificate_(certificate)
        , cellIdx_(cellIdx)
    {
        if (PTFlashCertificateSettings::mode() != PTFlashCertificateSettings::Mode::Off) {
            current() = this;
        }
    }

    ~PTFlashCertificateScope()
    {
        if (current() == this) {
            current() = nullptr;
        }
    }

    PTFlashCertificateScope(const PTFlashCertificateScope&) = delete;
    PTFlashCertificateScope& operator=(const PTFlashCertificateScope&) = delete;

    static PTFlashCertificateScope*& current()
    {
        static thread_local PTFlashCertificateScope* scope = nullptr;
        return scope;
    }

    Certificate& certificate() const
    {
        return certificate_;
    }

    int cellIdx() const
    {
        return cellIdx_;
    }

private:
    Certificate& certificate_;
    int cellIdx_;
};

/*!
 * \brief The skip at the stability test of a cold start, as PTFlash uses it.
 */
template <class Scalar, class FluidSystem>
class PTFlashCertifiedSkip
{
    static constexpr int numComponents = FluidSystem::numComponents;
    static constexpr int oilPhaseIdx = FluidSystem::oilPhaseIdx;
    static constexpr int gasPhaseIdx = FluidSystem::gasPhaseIdx;
    using Scope = PTFlashCertificateScope<Scalar, numComponents>;
    using Certificate = typename Scope::Certificate;
    using Settings = PTFlashCertificateSettings;
    using Counters = PTFlashCertificateCounters;
    using Plane = std::array<std::array<Scalar, numComponents>, 2>;

public:
    //! How far the bound must stay above zero: the stored distance comes from a
    //! trial converged to \f$\sum_i (R_i - 1)^2 < 10^{-10}\f$, so it is known to
    //! about \f$10^{-5}\f$.
    static constexpr Scalar marginTolerance = 1e-4;

    //! How the two trials of a stability test ended.
    struct Trials
    {
        bool vapourTrivial = true;
        bool liquidTrivial = true;
        Scalar vapourSum = 0;
        Scalar liquidSum = 0;
    };

    /*!
     * \brief The check at the stability test of a cold start.
     *
     * Where a scope is open and the cell has a certificate, it evaluates the
     * feed on both roots and decides whether the test may be skipped; after a
     * test, record() keeps the certificate of a stable result. The feed is
     * evaluated only where a certificate is checked or kept: a cell whose
     * trials collapse costs nothing.
     */
    class Check
    {
    public:
        template <class FlashFluidState, class ComponentVector>
        Check(const FlashFluidState& fluid_state,
              const ComponentVector& z,
              const unsigned eosRegionIdx)
            : scope_(Scope::current())
        {
            if (scope_ == nullptr) {
                return;
            }
            auto& counters = Counters::get();
            const Scalar oil_pressure = getValue(fluid_state.pressure(oilPhaseIdx));
            const Scalar gas_pressure = getValue(fluid_state.pressure(gasPhaseIdx));
            if (oil_pressure != gas_pressure) {
                ++counters.unequalPressures;
                return;
            }
            equalPressures_ = true;
            pressure_ = oil_pressure;
            temperature_ = getValue(fluid_state.temperature(0));
            const Certificate& certificate = scope_->certificate();
            if (!certificate.valid || certificate.cellIdx != scope_->cellIdx()
                || certificate.temperature != temperature_) {
                ++counters.uncertified;
                return;
            }
            evaluated_ = true;
            feedEvaluated_ = feedPlane_(fluid_state, z, eosRegionIdx);
            certified_ = feedEvaluated_
                && certificate.margin - bound_(certificate) > marginTolerance;
            if (!certified_) {
                ++counters.tooShort;
            }
            else {
                ++counters.skipped;
            }
        }

        //! Whether the flash skips the test: the feed is certified stable.
        bool skip() const
        {
            return certified_ && Settings::mode() == Settings::Mode::Certified;
        }

        /*!
         * \brief After a test: a stable result with a non-trivial trial leaves
         *        the cell a certificate; any other result removes it.
         *
         * In check mode a certified feed keeps the certificate it had, as the
         * skip does; the test's result is compared with it. The arguments after
         * \p trials are those of the constructor.
         */
        template <class FlashFluidState, class ComponentVector>
        void record(const bool is_stable,
                    const Trials& trials,
                    const FlashFluidState& fluid_state,
                    const ComponentVector& z,
                    const unsigned eosRegionIdx)
        {
            if (scope_ == nullptr) {
                return;
            }
            auto& counters = Counters::get();
            ++counters.tests;
            Certificate& certificate = scope_->certificate();
            if (certified_) {
                if (!is_stable) {
                    ++counters.falseCertificates;
                    certificate.valid = false;
                }
                return;
            }
            certificate.valid = false;
            if (!is_stable || !equalPressures_) {
                return;
            }
            Scalar margin = std::numeric_limits<Scalar>::infinity();
            if (!trials.vapourTrivial) {
                margin = std::min(margin, -std::log(trials.vapourSum));
            }
            if (!trials.liquidTrivial) {
                margin = std::min(margin, -std::log(trials.liquidSum));
            }
            if (trials.vapourTrivial && trials.liquidTrivial) {
                ++counters.collapsed;
                return;
            }
            if (!(margin > marginTolerance)) {
                ++counters.noMargin;
                return;
            }
            if (!evaluated_) {
                evaluated_ = true;
                feedEvaluated_ = feedPlane_(fluid_state, z, eosRegionIdx);
            }
            if (!feedEvaluated_) {
                return;
            }
            certificate.valid = true;
            certificate.cellIdx = scope_->cellIdx();
            certificate.pressure = pressure_;
            certificate.temperature = temperature_;
            certificate.margin = margin;
            certificate.plane = plane_;
            ++counters.certificates;
        }

    private:
        //! The feed's tangent plane on the oil and the gas root, and the
        //! largest pure-component B at this pressure.
        template <class FlashFluidState, class ComponentVector>
        bool feedPlane_(const FlashFluidState& fluid_state,
                        const ComponentVector& z,
                        const unsigned eosRegionIdx)
        {
            using CubicEOS = Opm::CubicEOS<Scalar, FluidSystem>;
            using ParamCache = typename FluidSystem::template ParameterCache<Scalar>;
            FlashFluidState feed_state = fluid_state;
            for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
                if (!(getValue(z[compIdx]) > 0)) {
                    return false;
                }
                feed_state.setMoleFraction(oilPhaseIdx, compIdx, z[compIdx]);
                feed_state.setMoleFraction(gasPhaseIdx, compIdx, z[compIdx]);
            }
            ParamCache param_cache(eosRegionIdx);
            const int roots[2] = {oilPhaseIdx, gasPhaseIdx};
            for (int root = 0; root < 2; ++root) {
                const int phaseIdx = roots[root];
                param_cache.updatePhase(feed_state, phaseIdx);
                if (root == 1
                    && getValue(param_cache.molarVolume(gasPhaseIdx))
                        == getValue(param_cache.molarVolume(oilPhaseIdx))) {
                    // one real root: the same plane
                    plane_[1] = plane_[0];
                    continue;
                }
                for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
                    const Scalar phi = getValue(CubicEOS::computeFugacityCoefficient(
                        feed_state, param_cache, phaseIdx, compIdx));
                    if (!(phi > 0) || !std::isfinite(phi)) {
                        return false;
                    }
                    plane_[root][compIdx] = std::log(getValue(z[compIdx])) + std::log(phi);
                }
            }
            largestB_ = 0;
            for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
                largestB_ = std::max(largestB_,
                                     static_cast<Scalar>(getValue(param_cache.Bi(oilPhaseIdx, compIdx))));
            }
            return std::isfinite(largestB_);
        }

        //! epsilon of the bound between the certificate's state and this one.
        Scalar bound_(const Certificate& certificate) const
        {
            Scalar plane_shift = -std::numeric_limits<Scalar>::infinity();
            for (int root = 0; root < 2; ++root) {
                for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
                    plane_shift = std::max(plane_shift,
                                           plane_[root][compIdx] - certificate.plane[root][compIdx]);
                }
            }
            // B_i grows with the pressure: at the larger one of the two.
            const Scalar largest_B = largestB_ * std::max(Scalar{1}, certificate.pressure / pressure_);
            const Scalar pressure_shift
                = std::max(Scalar{1}, largest_B) * std::abs(std::log(pressure_ / certificate.pressure));
            const Scalar bound = plane_shift + pressure_shift;
            return std::isfinite(bound) ? bound : std::numeric_limits<Scalar>::infinity();
        }

        Scope* scope_;
        bool equalPressures_ = false;
        bool evaluated_ = false;
        bool feedEvaluated_ = false;
        bool certified_ = false;
        Scalar pressure_ = 0;
        Scalar temperature_ = 0;
        Scalar largestB_ = 0;
        Plane plane_{};
    };

    //! At the end of a flash: a cell whose answer is not a single phase with
    //! Li's label (a stable test or a skip) keeps no certificate.
    static void finish(const bool single_phase_label)
    {
        Scope* scope = Scope::current();
        if (scope != nullptr && !single_phase_label) {
            scope->certificate().valid = false;
        }
    }
};

} // namespace Opm

#endif // OPM_PTFLASH_CERTIFICATE_HPP
