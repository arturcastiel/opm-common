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
 * <b>The remote certificate</b> (OPM_FLASH_CACHE_SKIP_REMOTE=1, with the mode
 * above). Where both trials collapsed (the remote region) the cell keeps the
 * state \f$c\f$ of that test, and a later test of a feed \f$s\f$ with one real
 * root is skipped where the following shows \f$s\f$ stable. Here
 * \f$tm\f$ is taken on the lowest-Gibbs root of \f$\mathbf w\f$, which is
 * no larger than on the root a trial uses. With \f$\Delta = \ln(p_s / p_c)\f$
 * and \f$B_i\f$ at \f$p_c\f$, for every \f$\mathbf w\f$ (one real root at \f$c\f$
 * and \f$s\f$; \f$B < Z < 1 + B\f$ on every root, \f$B\f$ linear in
 * \f$\mathbf w\f$, and the lowest-Gibbs root has \f$\partial_{\ln p} = Z - 1\f$
 * wherever it is smooth):
 *
 * \f[ tm(\mathbf w; s) \ge tm(\mathbf w; c) - e, \qquad
 *     e = \max_i \Big(d_i(s) - d_i(c)
 *         + \begin{cases} (1 - B_i)\,\Delta & \Delta \ge 0 \\
 *                         B_i\,|\Delta| & \Delta < 0 \end{cases}\Big), \f]
 *
 * a sharper form of the bound above (the plane's own pressure change is no
 * longer counted twice). Split \f$tm = KL(\mathbf w \| \mathbf z) + R\f$ into the
 * ideal part, the Kullback-Leibler divergence, and the residual part, whose
 * second derivative is \f$J_{ij} = n\,\partial \ln\varphi_i / \partial n_j\f$.
 * Along a segment from \f$\mathbf z_c\f$,
 * \f$tm(\mathbf z_c + \mathbf u) = \int_0^1 (1 - t)\,\mathbf u^T
 * [\mathrm{diag}(1 / \mathbf w) + J(\mathbf w)]\,\mathbf u\,dt\f$, and the same
 * without \f$J\f$ for \f$KL\f$. So if, on the ball
 * \f$N_r = \{\mathbf w : KL(\mathbf w \| \mathbf z_c) \le r\}\f$ (convex) and
 * for the pressures between \f$p_c\f$ and \f$p_s\f$,
 *
 * \f[ \mathbf u^T J(\mathbf w)\,\mathbf u \ge -(1 - \lambda^*)\,
 *     \mathbf u^T \mathrm{diag}(1 / \mathbf w)\,\mathbf u
 *     \quad (\textstyle\sum_i u_i = 0) \qquad (S) \f]
 *
 * (Michelsen's \f$\lambda_{\min}(B(\mathbf w)) \ge \lambda^*\f$ on all of \f$N_r\f$),
 * then \f$tm(\cdot; c) \ge \lambda^* KL \ge \lambda^* r\f$ on the boundary of
 * \f$N_r\f$ and \f$tm(\cdot; s)\f$ is convex on \f$N_r\f$. If moreover
 * \f$tm(\cdot; c)\f$ has no local minimum but the feed, its minimum outside
 * \f$N_r\f$ lies on the boundary (none lies on a face of the simplex, where
 * \f$\partial_{w_i} w_i \ln w_i \to -\infty\f$, nor where the lowest root
 * switches, a concave kink). With \f$r = (e + \tau) / \lambda^*\f$,
 * \f$tm(\cdot; s) \ge \tau\f$ outside \f$N_r\f$, \f$\mathbf z_s\f$ lies in \f$N_r\f$
 * (\f$tm(\mathbf z_s; s) = 0\f$), and there \f$tm(\cdot; s) \ge 0\f$: \f$s\f$ is
 * stable, and the trials of its test end on the trivial solution or with
 * \f$S < 1\f$ (where a trial has converged,
 * \f$\ln S \le -tm(\mathbf w) + 10^{-5}\f$).
 *
 * (S) is checked, not proven: on \f$N_r\f$, \f$w_i \le t_i = z_{c,i} + r +
 * \sqrt{r^2 + 2 z_{c,i} r}\f$ (\f$KL \ge (w_i - z_i)^2 / (2 w_i)\f$, by grouping
 * the other components) and \f$|\mathbf w - \mathbf z_c|_2 \le \sqrt r\f$
 * (Pinsker), and \f$J\f$ is taken to change by at most
 * remoteSlopeSafety times its finite-difference slopes at \f$c\f$,
 * \f$|J_{ij}(\mathbf w, p) - J_{ij}(c)| \le \sigma (\Lambda_{ij}
 * |\mathbf w - \mathbf z_c|_2 + \Pi_{ij} |\Delta|)\f$. Then (S) holds where
 * \f$\epsilon = \sigma \big(\sum_{ij} t_i t_j (\Lambda_{ij} \sqrt r +
 * \Pi_{ij} |\Delta|)^2\big)^{1/2} < 1 - \lambda^*\f$ and
 * \f$J(c) + \mathrm{diag}((1 - \lambda^* - \epsilon) / t_i)\f$ is positive
 * definite on the vectors summing to zero; it is tried with \f$\lambda^* =
 * 1/2\f$ and \f$1/4\f$.
 *
 * Assumed, not proven: (1) \f$tm(\cdot; c)\f$ has no local minimum but the feed
 * (the remote region, as the collapse of both trials indicates; the test itself
 * assumes no trial phase below the plane was missed); (2) the change of
 * \f$J\f$ stays within the bound above, and the cubic keeps one smooth root on
 * \f$N_r\f$; (3) the reference test ends on a stable feed with such a basin as
 * described (trivial solution or \f$S < 1\f$). The curvature data of \f$c\f$
 * (\f$\mathbf d(c)\f$ and \f$J(c)\f$, one evaluation; the slopes \f$\Lambda\f$,
 * \f$\Pi\f$, \f$n\f$ more) are computed at the first check that needs them. A
 * kept state that fails even for \f$e = 0\f$ is dropped; a cell whose checks
 * fail waits a growing number of its next tests (0, 1, 3, ... 63) before it
 * checks again. Neither changes an answer, only which tests are skipped.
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

#include <dune/common/fmatrix.hh>

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <optional>
#include <vector>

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

    //! Whether the remote certificate acts too (OPM_FLASH_CACHE_SKIP_REMOTE=1),
    //! in the mode above.
    static bool remote()
    {
        return remoteInstance_();
    }

    //! Replace the remote switch (tests); not while a flash runs.
    static void setRemote(const bool remote)
    {
        remoteInstance_() = remote;
    }

private:
    static Mode& instance_()
    {
        static Mode mode = fromEnvironment_();
        return mode;
    }

    static bool& remoteInstance_()
    {
        static bool remote = [] {
            const char* value = std::getenv("OPM_FLASH_CACHE_SKIP_REMOTE");
            return value != nullptr && std::strcmp(value, "1") == 0;
        }();
        return remote;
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
    //! the remote certificate: states kept, checks, tests skipped (check mode:
    //! certified and run anyway), checks refused, tests run while a cell waits,
    //! curvature data computed and failed, feeds with two roots, and in check
    //! mode the certificates the test contradicts
    std::atomic<long> remoteStates{0};
    std::atomic<long> remoteChecks{0};
    std::atomic<long> remoteSkipped{0};
    std::atomic<long> remoteRefused{0};
    std::atomic<long> remoteUseless{0};
    std::atomic<long> remoteWaits{0};
    std::atomic<long> remoteData{0};
    std::atomic<long> remoteNoData{0};
    std::atomic<long> remoteTwoRoots{0};
    std::atomic<long> remoteFalseCertificates{0};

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
        if (PTFlashCertificateSettings::remote()) {
            std::fprintf(stderr,
                         "FLASHSKIP_REMOTE states=%ld checks=%ld skipped=%ld refused=%ld useless=%ld "
                         "waits=%ld data=%ld no_data=%ld two_roots=%ld false_certificates=%ld\n",
                         remoteStates.load(), remoteChecks.load(), remoteSkipped.load(),
                         remoteRefused.load(), remoteUseless.load(), remoteWaits.load(),
                         remoteData.load(),
                         remoteNoData.load(), remoteTwoRoots.load(),
                         remoteFalseCertificates.load());
        }
    }
};

/*!
 * \brief What the remote certificate keeps of a cell's last test whose trials
 *        both collapsed: the state, and once computed its plane, J and the
 *        slopes of J.
 */
template <class Scalar, int numComponents>
struct PTFlashRemoteState
{
    static constexpr int numEntries = numComponents * (numComponents + 1) / 2;

    //! the plane and J computed, and the slopes
    bool ready = false;
    bool slopes = false;
    Scalar pressure = 0;
    Scalar temperature = 0;
    std::array<Scalar, numComponents> composition{};
    std::array<Scalar, numComponents> plane{};
    //! J of the feed and the slopes Lambda, Pi (lower triangles, row by row)
    std::array<Scalar, numEntries> curvature{};
    std::array<Scalar, numEntries> compositionSlope{};
    std::array<Scalar, numEntries> pressureSlope{};
};

/*!
 * \brief What a cell keeps of its last stability test that found it stable:
 *        the state, the smallest non-trivial trial distance and the feed's
 *        tangent plane on the oil and on the gas root; or, where both trials
 *        collapsed, the remote certificate's state.
 */
template <class Scalar, int numComponents>
struct PTFlashCertificate
{
    bool valid = false;
    //! The remote certificate keeps a state (in remoteState), and how many
    //! checks failed in a row and how many tests the cell waits.
    bool remote = false;
    unsigned char remoteFailures = 0;
    unsigned char remoteWait = 0;
    int cellIdx = -1;
    Scalar pressure = 0;
    Scalar temperature = 0;
    Scalar margin = 0;
    std::array<std::array<Scalar, numComponents>, 2> plane{};
    //! The state of the last test whose trials both collapsed, with its
    //! curvature data: empty until the cell keeps one, so a cell costs one
    //! empty vector where the remote certificate is off.
    std::vector<PTFlashRemoteState<Scalar, numComponents>> remoteState;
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
    using RemoteState = PTFlashRemoteState<Scalar, numComponents>;
    using Settings = PTFlashCertificateSettings;
    using Counters = PTFlashCertificateCounters;
    using Plane = std::array<std::array<Scalar, numComponents>, 2>;
    using Vector = std::array<Scalar, numComponents>;
    using Matrix = Dune::FieldMatrix<Scalar, numComponents, numComponents>;
    using ParamCache = typename FluidSystem::template ParameterCache<Scalar>;

public:
    //! How far the bound must stay above zero: the stored distance comes from a
    //! trial converged to \f$\sum_i (R_i - 1)^2 < 10^{-10}\f$, so it is known to
    //! about \f$10^{-5}\f$.
    static constexpr Scalar marginTolerance = 1e-4;

    //! The remote certificate's factor on the finite-difference slopes of J.
    static constexpr Scalar remoteSlopeSafety = 2;
    //! Its finite-difference steps: in composition, and in ln p.
    static constexpr Scalar remoteCompositionStep = 1e-2;
    static constexpr Scalar remotePressureStep = 1e-2;
    //! A cell whose checks failed waits 2^(f - 1) - 1 of its tests, f
    //! counting a refusal once, a useless kept state twice (at most
    //! remoteMaxFailures), and zero after a skip.
    static constexpr int remoteMaxFailures = 7;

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
        /*!
         * \param curvature The function giving \f$n\,\partial \ln\varphi_i /
         *        \partial n_j\f$ of a phase from a parameter cache updated for
         *        it, as PTFlash::fugacityCompositionDerivatives_(); used by the
         *        remote certificate only.
         */
        template <class FlashFluidState, class ComponentVector, class Curvature>
        Check(const FlashFluidState& fluid_state,
              const ComponentVector& z,
              const unsigned eosRegionIdx,
              const Curvature& curvature)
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
            Certificate& certificate = scope_->certificate();
            const bool same_cell = certificate.cellIdx == scope_->cellIdx();
            if (Settings::remote() && certificate.remote && same_cell
                && certificate.remoteState.front().temperature == temperature_) {
                checkRemote_(certificate, fluid_state, z, eosRegionIdx, curvature);
                return;
            }
            if (!certificate.valid || !same_cell || certificate.temperature != temperature_) {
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
         * \brief The feed's molar volumes on the oil and on the gas root, as
         *        far as the check evaluated them: Li's label of a skipped test
         *        reads them instead of evaluating the roots again.
         *
         * \return how many roots were evaluated: 0, 1 (the oil root) or 2
         */
        int feedVolumes(Scalar& oil_volume, Scalar& gas_volume) const
        {
            oil_volume = volumes_[0];
            gas_volume = volumes_[1];
            return evaluatedRoots_;
        }

        /*!
         * \brief The parameter cache that the check, or record(), updated for
         *        the feed on the oil and then on the gas root at the phase
         *        pressures; nullptr where it did not evaluate both roots.
         */
        const ParamCache* feedCache() const
        {
            return evaluatedRoots_ == 2 ? &*feedCache_ : nullptr;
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
                    ++(remote_ ? counters.remoteFalseCertificates : counters.falseCertificates);
                    certificate.valid = false;
                    certificate.remote = false;
                }
                return;
            }
            certificate.valid = false;
            certificate.remote = false;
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
                if (Settings::remote()) {
                    keepRemote_(certificate, z);
                }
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
            FlashFluidState feed_state = fluid_state;
            for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
                if (!(getValue(z[compIdx]) > 0)) {
                    return false;
                }
                feed_state.setMoleFraction(oilPhaseIdx, compIdx, z[compIdx]);
                feed_state.setMoleFraction(gasPhaseIdx, compIdx, z[compIdx]);
            }
            ParamCache& param_cache = feedCache_.emplace(eosRegionIdx);
            const int roots[2] = {oilPhaseIdx, gasPhaseIdx};
            for (int root = 0; root < 2; ++root) {
                const int phaseIdx = roots[root];
                param_cache.updatePhase(feed_state, phaseIdx);
                volumes_[root] = getValue(param_cache.molarVolume(phaseIdx));
                evaluatedRoots_ = root + 1;
                if (root == 1) {
                    oneRoot_ = getValue(param_cache.molarVolume(gasPhaseIdx))
                        == getValue(param_cache.molarVolume(oilPhaseIdx));
                }
                if (root == 1 && oneRoot_) {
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
                B_[compIdx] = getValue(param_cache.Bi(oilPhaseIdx, compIdx));
                largestB_ = std::max(largestB_, B_[compIdx]);
            }
            return std::isfinite(largestB_);
        }

        //! The remote certificate at the test of a cell that keeps a remote
        //! state: its check,
        //! unless the cell waits after failed checks.
        template <class FlashFluidState, class ComponentVector, class Curvature>
        void checkRemote_(Certificate& certificate,
                          const FlashFluidState& fluid_state,
                          const ComponentVector& z,
                          const unsigned eosRegionIdx,
                          const Curvature& curvature)
        {
            auto& counters = Counters::get();
            if (certificate.remoteWait > 0) {
                --certificate.remoteWait;
                ++counters.remoteWaits;
                return;
            }
            ++counters.remoteChecks;
            // useless: not even the smallest ball around the kept state passes
            // (decided before this feed is evaluated, and it stays so);
            // otherwise a refusal means the move was too large
            bool useless = false;
            bool certified = false;
            RemoteState& state = certificate.remoteState.front();
            if (!state.ready) {
                if (!remoteData_(state, fluid_state, eosRegionIdx, curvature, false)) {
                    ++counters.remoteNoData;
                    useless = true;
                }
                else {
                    useless = !remoteCertifies_(state, Scalar{0}, Scalar{0}, false);
                }
            }
            if (!useless) {
                evaluated_ = true;
                feedEvaluated_ = feedPlane_(fluid_state, z, eosRegionIdx);
                if (!feedEvaluated_ || !oneRoot_) {
                    ++counters.remoteTwoRoots;
                }
                else {
                    const Scalar e = remoteShift_(state);
                    const Scalar log_ratio = std::log(pressure_ / state.pressure);
                    // without the slopes (epsilon = 0) the test can only pass more
                    if (remoteCertifies_(state, e, log_ratio, false)) {
                        if (!state.slopes) {
                            if (remoteData_(state, fluid_state, eosRegionIdx, curvature, true)) {
                                ++counters.remoteData;
                            }
                            else {
                                ++counters.remoteNoData;
                                useless = true;
                            }
                        }
                        if (!useless) {
                            certified = remoteCertifies_(state, e, log_ratio, true);
                            useless = !certified
                                && !remoteCertifies_(state, Scalar{0}, Scalar{0}, true);
                        }
                    }
                }
            }
            if (certified) {
                certified_ = true;
                remote_ = true;
                certificate.remoteFailures = 0;
                ++counters.remoteSkipped;
                return;
            }
            ++counters.remoteRefused;
            int failures = certificate.remoteFailures + 1;
            if (useless) {
                ++counters.remoteUseless;
                certificate.remote = false;
                ++failures;
            }
            failures = std::min(failures, remoteMaxFailures);
            certificate.remoteFailures = static_cast<unsigned char>(failures);
            certificate.remoteWait = static_cast<unsigned char>((1 << (failures - 1)) - 1);
        }

        //! After a test whose trials both collapsed: the state, for a later
        //! check (its curvature data are computed then).
        template <class ComponentVector>
        void keepRemote_(Certificate& certificate, const ComponentVector& z)
        {
            for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
                if (!(getValue(z[compIdx]) > 0)) {
                    return;
                }
            }
            if (certificate.remoteState.empty()) {
                certificate.remoteState.resize(1);
            }
            RemoteState& state = certificate.remoteState.front();
            for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
                state.composition[compIdx] = getValue(z[compIdx]);
            }
            state.ready = false;
            state.slopes = false;
            state.pressure = pressure_;
            state.temperature = temperature_;
            certificate.remote = true;
            certificate.cellIdx = scope_->cellIdx();
            ++Counters::get().remoteStates;
        }

        /*!
         * \brief The curvature data of the kept state c: its plane
         *        \f$\mathbf d(c)\f$, \f$J(c)\f$, and the slopes of \f$J\f$ in
         *        composition (forward differences from the largest component
         *        towards each other one) and in \f$\ln p\f$.
         *
         * \return false where c, or a point of a difference, has more than one
         *         real root or cannot be evaluated
         */
        template <class FlashFluidState, class Curvature>
        static bool remoteData_(RemoteState& state,
                                const FlashFluidState& fluid_state,
                                const unsigned eosRegionIdx,
                                const Curvature& curvature,
                                const bool slopes)
        {
            using CubicEOS = Opm::CubicEOS<Scalar, FluidSystem>;
            using ParamCache = typename FluidSystem::template ParameterCache<Scalar>;
            const Scalar temperature = state.temperature;
            const Vector& z = state.composition;
            FlashFluidState kept_state = fluid_state;
            // J at (p, w) on the one real root; the plane too, if asked.
            const auto evaluate = [&](const Scalar p, const Vector& w, Matrix& J, Vector* plane) {
                kept_state.setPressure(oilPhaseIdx, p);
                kept_state.setPressure(gasPhaseIdx, p);
                for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
                    kept_state.setMoleFraction(oilPhaseIdx, compIdx, w[compIdx]);
                    kept_state.setMoleFraction(gasPhaseIdx, compIdx, w[compIdx]);
                }
                ParamCache param_cache(eosRegionIdx);
                param_cache.updatePhase(kept_state, gasPhaseIdx);
                param_cache.updatePhase(kept_state, oilPhaseIdx);
                if (getValue(param_cache.molarVolume(gasPhaseIdx))
                    != getValue(param_cache.molarVolume(oilPhaseIdx))) {
                    return false;
                }
                if (plane != nullptr) {
                    for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
                        const Scalar phi = getValue(CubicEOS::computeFugacityCoefficient(
                            kept_state, param_cache, oilPhaseIdx, compIdx));
                        if (!(phi > 0) || !std::isfinite(phi)) {
                            return false;
                        }
                        (*plane)[compIdx] = std::log(w[compIdx]) + std::log(phi);
                    }
                }
                if (!curvature(param_cache, static_cast<unsigned>(oilPhaseIdx), p, temperature, w, J)) {
                    return false;
                }
                for (int i = 0; i < numComponents; ++i) {
                    for (int j = 0; j < numComponents; ++j) {
                        if (!std::isfinite(J[i][j])) {
                            return false;
                        }
                    }
                }
                return true;
            };
            const Scalar pressure = state.pressure;
            Matrix J_c, J;
            Vector plane;
            try {
                int entry = 0;
                if (!slopes) {
                    // stage one: the plane and J of the kept state
                    if (!evaluate(pressure, z, J_c, &plane)) {
                        return false;
                    }
                    for (int i = 0; i < numComponents; ++i) {
                        for (int j = 0; j <= i; ++j, ++entry) {
                            state.curvature[entry] = J_c[i][j];
                        }
                    }
                    state.plane = plane;
                    state.ready = true;
                    state.slopes = false;
                    return true;
                }
                // stage two: the slopes, with J_c as kept
                for (int i = 0; i < numComponents; ++i) {
                    for (int j = 0; j <= i; ++j, ++entry) {
                        J_c[i][j] = state.curvature[entry];
                        J_c[j][i] = state.curvature[entry];
                    }
                }
                const int largest = static_cast<int>(std::max_element(z.begin(), z.end()) - z.begin());
                const Scalar step = remoteCompositionStep / std::sqrt(Scalar{2});
                if (!(z[largest] > step)) {
                    return false;
                }
                // Lambda_ij^2 = 2 sum_k ((J_ij(z + h v_k) - J_ij(c)) / h)^2, v_k =
                // (e_k - e_largest) / sqrt(2): the factor 2 covers the directions
                // not being orthogonal.
                std::array<Scalar, RemoteState::numEntries> slope2{};
                for (int k = 0; k < numComponents; ++k) {
                    if (k == largest) {
                        continue;
                    }
                    Vector w = z;
                    w[k] += step;
                    w[largest] -= step;
                    if (!evaluate(pressure, w, J, nullptr)) {
                        return false;
                    }
                    entry = 0;
                    for (int i = 0; i < numComponents; ++i) {
                        for (int j = 0; j <= i; ++j, ++entry) {
                            const Scalar slope = (J[i][j] - J_c[i][j]) / remoteCompositionStep;
                            slope2[entry] += 2 * slope * slope;
                        }
                    }
                }
                if (!evaluate(pressure * std::exp(remotePressureStep), z, J, nullptr)) {
                    return false;
                }
                entry = 0;
                for (int i = 0; i < numComponents; ++i) {
                    for (int j = 0; j <= i; ++j, ++entry) {
                        state.compositionSlope[entry] = std::sqrt(slope2[entry]);
                        state.pressureSlope[entry]
                            = std::abs(J[i][j] - J_c[i][j]) / remotePressureStep;
                    }
                }
            }
            catch (const std::exception&) {
                return false;
            }
            state.slopes = true;
            return true;
        }

        //! The transfer bound e between the kept state and this feed (one
        //! real root, evaluated by feedPlane_()), B_i at the kept pressure.
        Scalar remoteShift_(const RemoteState& state) const
        {
            const Scalar pressure_ratio = state.pressure / pressure_;
            const Scalar log_ratio = std::log(pressure_ / state.pressure);
            Scalar e = -std::numeric_limits<Scalar>::infinity();
            for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
                const Scalar B = B_[compIdx] * pressure_ratio;
                const Scalar trial_shift
                    = log_ratio >= 0 ? (1 - B) * log_ratio : -B * log_ratio;
                e = std::max(e, plane_[0][compIdx] - state.plane[compIdx] + trial_shift);
            }
            return e;
        }

        /*!
         * \brief The remote certificate's test for a transfer bound \p e and
         *        the pressure move \p log_ratio = ln(p / p_c) (lambda* = 1/2,
         *        then 1/4). Without \p slopes it takes epsilon = 0: a necessary
         *        condition only.
         */
        static bool remoteCertifies_(const RemoteState& state,
                                     const Scalar e,
                                     const Scalar log_ratio,
                                     const bool slopes)
        {
            if (!std::isfinite(e) || !std::isfinite(log_ratio)) {
                return false;
            }
            for (const Scalar lambda : {Scalar{0.5}, Scalar{0.25}}) {
                const Scalar r = (e + marginTolerance) / lambda;
                if (!(r > 0)) {
                    continue;
                }
                const Scalar root_r = std::sqrt(r);
                Vector top;
                for (int i = 0; i < numComponents; ++i) {
                    const Scalar z_i = state.composition[i];
                    top[i] = std::min(Scalar{1}, z_i + r + std::sqrt(r * r + 2 * z_i * r));
                }
                Scalar sum = 0;
                int entry = 0;
                for (int i = 0; slopes && i < numComponents; ++i) {
                    for (int j = 0; j <= i; ++j, ++entry) {
                        const Scalar bound = top[i] * top[j]
                            * std::pow(state.compositionSlope[entry] * root_r
                                           + state.pressureSlope[entry] * std::abs(log_ratio),
                                       2);
                        sum += i == j ? bound : 2 * bound;
                    }
                }
                const Scalar epsilon = remoteSlopeSafety * std::sqrt(sum);
                if (!(epsilon < 1 - lambda)) {
                    continue;
                }
                Matrix H;
                entry = 0;
                for (int i = 0; i < numComponents; ++i) {
                    for (int j = 0; j <= i; ++j, ++entry) {
                        H[i][j] = state.curvature[entry];
                        H[j][i] = state.curvature[entry];
                    }
                    H[i][i] += (1 - lambda - epsilon) / top[i];
                }
                if (positiveOnSumZero_(H)) {
                    return true;
                }
            }
            return false;
        }

        /*!
         * \brief Whether \f$\mathbf u^T H \mathbf u > 0\f$ for every
         *        \f$\mathbf u \ne 0\f$ with \f$\sum_i u_i = 0\f$: the Cholesky
         *        factorisation of \f$Q^T H Q\f$, Q the Helmert basis of those
         *        vectors.
         */
        static bool positiveOnSumZero_(const Matrix& H)
        {
            constexpr int m = numComponents - 1;
            if constexpr (m < 1) {
                return true;
            }
            else {
                // column k of Q: 1 / sqrt((k + 1)(k + 2)) on rows 0..k,
                // -(k + 1) / sqrt((k + 1)(k + 2)) on row k + 1
                std::array<std::array<Scalar, m>, numComponents> HQ{};
                for (int k = 0; k < m; ++k) {
                    const Scalar q = 1 / std::sqrt(Scalar((k + 1) * (k + 2)));
                    for (int i = 0; i < numComponents; ++i) {
                        Scalar sum = 0;
                        for (int j = 0; j <= k; ++j) {
                            sum += H[i][j];
                        }
                        HQ[i][k] = q * (sum - (k + 1) * H[i][k + 1]);
                    }
                }
                std::array<std::array<Scalar, m>, m> A{};
                for (int a = 0; a < m; ++a) {
                    const Scalar q = 1 / std::sqrt(Scalar((a + 1) * (a + 2)));
                    for (int b = 0; b <= a; ++b) {
                        Scalar sum = 0;
                        for (int i = 0; i <= a; ++i) {
                            sum += HQ[i][b];
                        }
                        A[a][b] = q * (sum - (a + 1) * HQ[a + 1][b]);
                    }
                }
                for (int j = 0; j < m; ++j) {
                    Scalar diagonal = A[j][j];
                    for (int k = 0; k < j; ++k) {
                        diagonal -= A[j][k] * A[j][k];
                    }
                    if (!(diagonal > 0)) {
                        return false;
                    }
                    const Scalar root = std::sqrt(diagonal);
                    A[j][j] = root;
                    for (int i = j + 1; i < m; ++i) {
                        Scalar entry = A[i][j];
                        for (int k = 0; k < j; ++k) {
                            entry -= A[i][k] * A[j][k];
                        }
                        A[i][j] = entry / root;
                    }
                }
                return true;
            }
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
        //! certified by the remote certificate
        bool remote_ = false;
        //! the feed has one real root (feedPlane_())
        bool oneRoot_ = false;
        Scalar pressure_ = 0;
        Scalar temperature_ = 0;
        Scalar largestB_ = 0;
        //! the feed's molar volumes on the oil and the gas root (feedPlane_())
        int evaluatedRoots_ = 0;
        std::array<Scalar, 2> volumes_{};
        //! the cache of those evaluations (feedPlane_())
        std::optional<ParamCache> feedCache_;
        Plane plane_{};
        Vector B_{};
    };

    //! At the end of a flash: a cell whose answer is not a single phase with
    //! Li's label (a stable test or a skip) keeps no certificate.
    static void finish(const bool single_phase_label)
    {
        Scope* scope = Scope::current();
        if (scope != nullptr && !single_phase_label) {
            scope->certificate().valid = false;
            scope->certificate().remote = false;
        }
    }
};

} // namespace Opm

#endif // OPM_PTFLASH_CERTIFICATE_HPP
