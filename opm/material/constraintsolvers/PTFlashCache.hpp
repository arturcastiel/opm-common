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
 * \brief A cache of exact flash results that only feeds the flash.
 *
 * The exact flash still converges every answer and decides every phase
 * state; the cache changes how the flash starts and where the derivatives
 * of its answer come from. Nothing of the cache enters a residual.
 *
 * The state of a cell is \f$\mathbf s = (p, z_0, \dots, z_{n-2})\f$ (the
 * last mole fraction is dependent) and the answer of a two-phase flash is
 * \f$\mathbf u = (\mathbf x, \mathbf y, L)\f$. The derivatives the simulator
 * needs are \f$J = \partial \mathbf u / \partial \mathbf s\f$, which the
 * flash obtains by the implicit function theorem (its derivative pass).
 *
 * Derivatives (PTFlashCacheSettings::derivatives):
 * - Exact: the derivative pass of the flash (the default).
 * - Chord: a cell reuses the \f$J\f$ of its last derivative pass while its
 *   state moved less than \c delta from the state of that pass (relative in
 *   p, absolute in z); otherwise the derivative pass runs and becomes the
 *   cell's new anchor. No table.
 * - Table: the slopes of the multilinear interpolant (Kuhn simplices from
 *   five axes on) of the exact flashes at the corners of the box in
 *   \f$(\ln p, z_0, \dots, z_{n-2})\f$ that holds the state, as in
 *   operator-based linearization; the derivative pass where a corner is not
 *   two-phase.
 * - Record: every derivative pass of the run is kept as a record
 *   \f$(\mathbf s, \mathbf u, J)\f$, the last few of each box of width
 *   \f$2\delta\f$ (in \f$\ln p\f$ and z; the key is a hash of the box index,
 *   and a collision only costs a lookup); a state takes the
 *   inverse-square-distance blend of the \f$J\f$ of the records of its box
 *   that lie within \c delta, else the derivative pass.
 *
 * Starts (PTFlashCacheSettings::seed), for a flash without a split from an
 * earlier flash (and, with \c seedWarm, also for one with a split, where the
 * start with the smaller fugacity residual is taken):
 * - Table: \f$\ln K\f$ interpolated in the box (all corners two-phase), then
 *   Rachford-Rice at the cell's own composition.
 * - Record: the nearer of the nearest record of the state's box and the
 *   cell's own last record, moved to the state to first order,
 *   \f$\mathbf u \approx \mathbf u_r + J_r (\mathbf s - \mathbf s_r)\f$,
 *   \f$K = y / x\f$.
 * A started split is kept only where it ends inside \f$(0, 1)\f$ with two
 * distinct phases and, for a flash the reference would have started with a
 * stability test, only where its Gibbs energy is below that of the feed (a
 * proof that the feed is unstable). Otherwise the flash runs again from the
 * start it was given.
 *
 * The cache is used only inside a PTFlashCacheScope, which a simulator opens
 * around the flash of a cell with the cell's PTFlashCacheCell; the table
 * and the records are per thread. Settings come from the environment:
 * OPM_FLASH_CACHE_DERIV (exact, chord, table, record), OPM_FLASH_CACHE_SEED
 * (off, table, record), OPM_FLASH_CACHE_SEED_WARM (0, 1),
 * OPM_FLASH_CACHE_DELTA (1e-3), OPM_FLASH_CACHE_N (intervals per axis, 32),
 * OPM_FLASH_CACHE_PMIN, OPM_FLASH_CACHE_PMAX (bar, 1 and 1000),
 * OPM_FLASH_CACHE_SAMPLE (k: every k-th two-phase flash also runs the
 * derivative pass and reports the error of the cached \f$J\f$ against it).
 *
 * Reference: D.V. Voskov, Operator-based linearization approach for modeling
 * of multiphase multi-component flow in porous media, J. Comput. Phys. 337
 * (2017); S.B. Pope, Computationally efficient implementation of combustion
 * chemistry using in situ adaptive tabulation, Combust. Theory Model. 1
 * (1997).
 */
#ifndef OPM_PTFLASH_CACHE_HPP
#define OPM_PTFLASH_CACHE_HPP

#include <opm/material/constraintsolvers/PTFlashMethod.hpp>
#include <opm/material/constraintsolvers/RachfordRice.hpp>
#include <opm/material/densead/Math.hpp>
#include <opm/material/fluidstates/CompositionalFluidState.hpp>

#include <dune/common/fvector.hh>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <string>
#include <type_traits>
#include <unordered_map>
#include <utility>
#include <vector>

namespace Opm {

//! What the cache does, read once from the environment.
struct PTFlashCacheSettings
{
    enum class Derivatives : std::uint8_t { Exact, Chord, Table, Record };
    enum class Seed : std::uint8_t { Off, Table, Record };

    Derivatives derivatives = Derivatives::Exact;
    Seed seed = Seed::Off;
    bool seedWarm = false;
    double delta = 1e-3;
    int intervals = 32;
    double pMin = 1e5;
    double pMax = 1e8;
    long sample = 0;

    bool active() const
    {
        return derivatives != Derivatives::Exact || seed != Seed::Off || sample > 0;
    }

    bool usesLattice() const
    {
        return derivatives == Derivatives::Table || derivatives == Derivatives::Record
            || seed != Seed::Off;
    }

    static const PTFlashCacheSettings& get()
    {
        return instance_();
    }

    //! Replace the settings (tests); not while a flash runs.
    static void set(const PTFlashCacheSettings& settings)
    {
        instance_() = settings;
    }

    static PTFlashCacheSettings fromEnvironment()
    {
        PTFlashCacheSettings s;
        const auto text = [](const char* name) {
            const char* value = std::getenv(name);
            return std::string(value ? value : "");
        };
        const std::string deriv = text("OPM_FLASH_CACHE_DERIV");
        if (deriv == "chord") {
            s.derivatives = Derivatives::Chord;
        }
        else if (deriv == "table") {
            s.derivatives = Derivatives::Table;
        }
        else if (deriv == "record") {
            s.derivatives = Derivatives::Record;
        }
        const std::string seed = text("OPM_FLASH_CACHE_SEED");
        if (seed == "table") {
            s.seed = Seed::Table;
        }
        else if (seed == "record") {
            s.seed = Seed::Record;
        }
        if (!text("OPM_FLASH_CACHE_SEED_WARM").empty()) {
            s.seedWarm = std::atoi(text("OPM_FLASH_CACHE_SEED_WARM").c_str()) != 0;
        }
        if (!text("OPM_FLASH_CACHE_DELTA").empty()) {
            s.delta = std::atof(text("OPM_FLASH_CACHE_DELTA").c_str());
        }
        if (!text("OPM_FLASH_CACHE_N").empty()) {
            s.intervals = std::max(1, std::atoi(text("OPM_FLASH_CACHE_N").c_str()));
        }
        if (!text("OPM_FLASH_CACHE_PMIN").empty()) {
            s.pMin = 1e5 * std::atof(text("OPM_FLASH_CACHE_PMIN").c_str());
        }
        if (!text("OPM_FLASH_CACHE_PMAX").empty()) {
            s.pMax = 1e5 * std::atof(text("OPM_FLASH_CACHE_PMAX").c_str());
        }
        if (!text("OPM_FLASH_CACHE_SAMPLE").empty()) {
            s.sample = std::atol(text("OPM_FLASH_CACHE_SAMPLE").c_str());
        }
        return s;
    }

private:
    static PTFlashCacheSettings& instance_()
    {
        static PTFlashCacheSettings settings = fromEnvironment();
        return settings;
    }
};

/*!
 * \brief What a cell keeps between its flashes: the state of its last
 *        derivative pass (the anchor) and the derivatives found there.
 */
template <class Scalar, int numComponents>
struct PTFlashCacheCell
{
    static constexpr int numStates = numComponents;
    static constexpr int numAnswers = 2 * numComponents + 1;

    bool hasAnchor = false;
    std::array<Scalar, numStates> anchor{};
    std::array<Scalar, numAnswers> answer{};
    std::array<Scalar, numAnswers * numStates> sensitivity{};
};

/*!
 * \brief Opens the cache for the flashes of one cell on this thread.
 *
 * \p warm tells whether the flash starts from a split of an earlier flash.
 * Inactive (and free) when the settings switch nothing on.
 */
template <class Scalar, int numComponents>
class PTFlashCacheScope
{
public:
    using Cell = PTFlashCacheCell<Scalar, numComponents>;

    PTFlashCacheScope(Cell& cell, int cellIdx, bool warm)
        : cell_(cell), cellIdx_(cellIdx), warm_(warm)
    {
        if (PTFlashCacheSettings::get().active()) {
            current() = this;
        }
    }

    ~PTFlashCacheScope()
    {
        if (current() == this) {
            current() = nullptr;
        }
    }

    PTFlashCacheScope(const PTFlashCacheScope&) = delete;
    PTFlashCacheScope& operator=(const PTFlashCacheScope&) = delete;

    static PTFlashCacheScope*& current()
    {
        static thread_local PTFlashCacheScope* scope = nullptr;
        return scope;
    }

    Cell& cell() const
    {
        return cell_;
    }

    int cellIdx() const
    {
        return cellIdx_;
    }

    bool warm() const
    {
        return warm_;
    }

    //! The cached derivatives this call computed but did not attach, for the
    //! sampled comparison against the derivative pass.
    std::array<Scalar, Cell::numAnswers * Cell::numStates> pending{};
    bool hasPending = false;
    bool sampled = false;

private:
    Cell& cell_;
    int cellIdx_;
    bool warm_;
};

/*!
 * \brief The hooks PTFlash::solve() calls, and the per-thread store of the
 *        table and the records.
 */
template <class Scalar, class FluidSystem>
class PTFlashCache
{
public:
    static constexpr int numComponents = FluidSystem::numComponents;
    static constexpr int numStates = numComponents;
    static constexpr int numAnswers = 2 * numComponents + 1;
    static constexpr int numAxes = numComponents;
    static constexpr int maxRecordsPerBox = 4;

    using Settings = PTFlashCacheSettings;
    using Scope = PTFlashCacheScope<Scalar, numComponents>;
    using Cell = PTFlashCacheCell<Scalar, numComponents>;
    using Sensitivity = std::array<Scalar, numAnswers * numStates>;
    using StateVector = std::array<Scalar, numStates>;
    using AnswerVector = std::array<Scalar, numAnswers>;
    using ComponentVector = Dune::FieldVector<Scalar, numComponents>;
    using ScalarFluidState = CompositionalFluidState<Scalar, FluidSystem>;

    enum class Phase : std::uint8_t { Failed, TwoPhase, Single, Outside };

    //! An exact flash at a lattice point.
    struct Vertex
    {
        Phase phase = Phase::Failed;
        AnswerVector u{};
        std::array<Scalar, numComponents> lnK{};
    };

    //! An exact derivative pass of the run.
    struct Record
    {
        StateVector s{};
        AnswerVector u{};
        Sensitivity J{};
        int cell = -1;
    };

    struct Box
    {
        std::array<Record, maxRecordsPerBox> records;
        int count = 0;
        int next = 0;
    };

    //! A state's box in the lattice and its position inside, each in [0, 1).
    struct Location
    {
        bool inside = false;
        std::array<int, numAxes> index{};
        std::array<Scalar, numAxes> fraction{};
    };

    struct Statistics
    {
        long twoPhase = 0;          //!< two-phase answers inside a scope
        long exactPasses = 0;       //!< derivative passes run
        long chordUsed = 0;
        long chordNoAnchor = 0;
        long chordMoved = 0;
        long tableUsed = 0;
        long tableOutside = 0;
        long tableNotTwoPhase = 0;
        long recordUsed = 0;
        long recordForeign = 0;     //!< blends with a record of another cell
        long recordNone = 0;
        long records = 0;
        long seedTried = 0;
        long seedForeign = 0;       //!< a record of the box was nearer than the cell's own
        long seedNone = 0;
        long seedColdApplied = 0;
        long seedWarmApplied = 0;   //!< the seed had the smaller residual
        long seedWarmKept = 0;      //!< the incoming start had the smaller residual
        long seedKept = 0;
        long seedRejectedSingle = 0;
        long seedRejectedGibbs = 0;
        long seedRejectedThrow = 0;
        long vertices = 0;
        long vertexFailures = 0;
        double vertexSeconds = 0.0;
        long sampled = 0;
        std::array<long, 8> errorBins{};  //!< log10 of the relative error: <-8, -8..-6, -6..-4, -4..-3, -3..-2, -2..-1, -1..0, >=0
        double errorSum = 0.0;
        double errorMax = 0.0;
    };

    // ------------------------------------------------------------ hooks

    /*!
     * \brief Run \p flash (the scalar flash of PTFlash), started from the
     *        cache where it has a start, keeping that result only where it
     *        is safe; otherwise from the start the caller gave.
     */
    template <class Flash, class FlashFunction>
    static auto solveScalar(ScalarFluidState& state,
                            const PTFlashMethod method,
                            const Scalar tolerance,
                            const unsigned eosRegionIdx,
                            const FlashFunction& flash)
    {
        Scope* scope = Scope::current();
        const auto& settings = Settings::get();
        if (!scope || settings.seed == Settings::Seed::Off) {
            return flash();
        }
        auto& self = get();
        const bool warm = state.L() > 0 && state.L() < 1;
        if (warm && !settings.seedWarm) {
            return flash();
        }
        ++self.stats_.seedTried;
        ComponentVector K;
        if (!self.template seedK_<Flash>(state, method, tolerance, eosRegionIdx, K)) {
            ++self.stats_.seedNone;
            return flash();
        }
        ComponentVector z, Kin;
        for (int i = 0; i < numComponents; ++i) {
            z[i] = state.moleFraction(i);
            Kin[i] = state.K(i);
        }
        const Scalar Lin = state.L();
        Scalar Lseed = -1;
        try {
            Lseed = RachfordRice::solve(K, z, 0);
        }
        catch (...) {
            Lseed = -1;
        }
        if (!(Lseed > 0 && Lseed < 1)) {
            ++self.stats_.seedNone;
            return flash();
        }
        if (warm) {
            // the start with the smaller fugacity residual wins
            const Scalar rin = fugacityResidual_(state, Kin, eosRegionIdx);
            const Scalar rseed = fugacityResidual_(state, K, eosRegionIdx);
            if (!(rseed < rin)) {
                ++self.stats_.seedWarmKept;
                return flash();
            }
            ++self.stats_.seedWarmApplied;
        }
        else {
            ++self.stats_.seedColdApplied;
        }
        for (int i = 0; i < numComponents; ++i) {
            state.setKvalue(i, K[i]);
        }
        state.setLvalue(Lseed);
        bool keep = false;
        try {
            auto result = flash();
            if (result.single_phase) {
                ++self.stats_.seedRejectedSingle;
            }
            else if (!warm && !splitBelowFeed_(state, eosRegionIdx)) {
                ++self.stats_.seedRejectedGibbs;
            }
            else {
                keep = true;
            }
            if (keep) {
                ++self.stats_.seedKept;
                return result;
            }
        }
        catch (...) {
            ++self.stats_.seedRejectedThrow;
        }
        for (int i = 0; i < numComponents; ++i) {
            state.setKvalue(i, Kin[i]);
        }
        state.setLvalue(Lin);
        return flash();
    }

    /*!
     * \brief Give the caller's x, y and L their values and cached
     *        derivatives.
     *
     * \return false where the derivative pass must run (then call record()
     *         after it).
     */
    template <class Flash, class FluidState>
    static bool derivatives(const ScalarFluidState& state,
                            FluidState& fluid_state,
                            const bool single_phase,
                            const PTFlashMethod method,
                            const Scalar tolerance,
                            const unsigned eosRegionIdx)
    {
        using ValueType = typename FluidState::ValueType;
        Scope* scope = Scope::current();
        if constexpr (std::is_same_v<ValueType, Scalar>) {
            return false;
        }
        else {
            if (!scope || single_phase) {
                return false;
            }
            auto& self = get();
            const auto& settings = Settings::get();
            ++self.stats_.twoPhase;
            scope->hasPending = false;
            scope->sampled = settings.sample > 0 && self.stats_.twoPhase % settings.sample == 0;

            StateVector s;
            stateOf_(fluid_state, s);
            Sensitivity J{};
            bool have = false;
            switch (settings.derivatives) {
            case Settings::Derivatives::Exact:
                break;
            case Settings::Derivatives::Chord: {
                const Cell& cell = scope->cell();
                if (!cell.hasAnchor) {
                    ++self.stats_.chordNoAnchor;
                }
                else if (distance_(s, cell.anchor) > settings.delta) {
                    ++self.stats_.chordMoved;
                }
                else {
                    J = cell.sensitivity;
                    have = true;
                    ++self.stats_.chordUsed;
                }
                break;
            }
            case Settings::Derivatives::Table:
                have = self.template tableSlopes_<Flash>(state, s, J, method, tolerance, eosRegionIdx);
                if (have) {
                    ++self.stats_.tableUsed;
                }
                break;
            case Settings::Derivatives::Record:
                have = self.recordBlend_(state, s, scope->cellIdx(), eosRegionIdx, J);
                if (have) {
                    ++self.stats_.recordUsed;
                }
                else {
                    ++self.stats_.recordNone;
                }
                break;
            }
            if (!have) {
                ++self.stats_.exactPasses;
                return false;
            }
            if (scope->sampled) {
                // the derivative pass runs as well; record() compares and
                // then attaches these, so the run takes the same path
                scope->pending = J;
                scope->hasPending = true;
                ++self.stats_.exactPasses;
                return false;
            }
            attach_(state, fluid_state, J);
            return true;
        }
    }

    //! After the derivative pass: keep its J (anchor, record), compare a
    //! sampled cached J against it.
    template <class FluidState>
    static void record(const ScalarFluidState& state,
                       FluidState& fluid_state,
                       const bool single_phase,
                       const unsigned eosRegionIdx)
    {
        using ValueType = typename FluidState::ValueType;
        Scope* scope = Scope::current();
        if constexpr (std::is_same_v<ValueType, Scalar>) {
            return;
        }
        else {
            if (!scope || single_phase) {
                return;
            }
            auto& self = get();
            const auto& settings = Settings::get();
            StateVector s;
            stateOf_(fluid_state, s);
            Sensitivity J;
            if (!sensitivityOf_(fluid_state, J)) {
                scope->hasPending = false;
                return;
            }
            if (scope->hasPending) {
                self.compare_(scope->pending, J, s);
                attach_(state, fluid_state, scope->pending);
                scope->hasPending = false;
                return;
            }
            Cell& cell = scope->cell();
            cell.hasAnchor = true;
            cell.anchor = s;
            cell.sensitivity = J;
            for (int i = 0; i < numComponents; ++i) {
                cell.answer[i] = state.moleFraction(FluidSystem::oilPhaseIdx, i);
                cell.answer[numComponents + i] = state.moleFraction(FluidSystem::gasPhaseIdx, i);
            }
            cell.answer[2 * numComponents] = state.L();
            if (settings.derivatives == Settings::Derivatives::Record
                || settings.seed == Settings::Seed::Record) {
                self.addRecord_(state, s, J, scope->cellIdx(), eosRegionIdx);
            }
        }
    }

    static PTFlashCache& get()
    {
        static thread_local PTFlashCache cache;
        return cache;
    }

    PTFlashCache() = default;
    PTFlashCache(const PTFlashCache&) = delete;
    PTFlashCache& operator=(const PTFlashCache&) = delete;

    ~PTFlashCache()
    {
        report();
    }

    const Statistics& statistics() const
    {
        return stats_;
    }

    void report() const
    {
        const auto& settings = Settings::get();
        if (!settings.active() || stats_.twoPhase + stats_.seedTried == 0) {
            return;
        }
        const auto& t = stats_;
        std::fprintf(stderr,
                     "FLASHCACHE settings deriv=%d seed=%d seedWarm=%d delta=%g N=%d pmin=%g pmax=%g sample=%ld\n",
                     int(settings.derivatives), int(settings.seed), int(settings.seedWarm), settings.delta,
                     settings.intervals, settings.pMin, settings.pMax, settings.sample);
        std::fprintf(stderr,
                     "FLASHCACHE deriv twoPhase=%ld exactPasses=%ld chordUsed=%ld chordNoAnchor=%ld chordMoved=%ld "
                     "tableUsed=%ld tableOutside=%ld tableNotTwoPhase=%ld recordUsed=%ld recordForeign=%ld "
                     "recordNone=%ld records=%ld\n",
                     t.twoPhase, t.exactPasses, t.chordUsed, t.chordNoAnchor, t.chordMoved, t.tableUsed,
                     t.tableOutside, t.tableNotTwoPhase, t.recordUsed, t.recordForeign, t.recordNone, t.records);
        std::fprintf(stderr,
                     "FLASHCACHE seed tried=%ld none=%ld foreign=%ld coldApplied=%ld warmApplied=%ld "
                     "warmKeptIncoming=%ld kept=%ld rejectedSingle=%ld rejectedGibbs=%ld rejectedThrow=%ld\n",
                     t.seedTried, t.seedNone, t.seedForeign, t.seedColdApplied, t.seedWarmApplied, t.seedWarmKept, t.seedKept,
                     t.seedRejectedSingle, t.seedRejectedGibbs, t.seedRejectedThrow);
        std::fprintf(stderr, "FLASHCACHE table vertices=%ld failures=%ld seconds=%.3f\n", t.vertices,
                     t.vertexFailures, t.vertexSeconds);
        if (t.sampled > 0) {
            std::fprintf(stderr,
                         "FLASHCACHE error sampled=%ld meanlog10=%.3f max=%.3e bins(<1e-8,-6,-4,-3,-2,-1,<1,>=1)="
                         "%ld,%ld,%ld,%ld,%ld,%ld,%ld,%ld\n",
                         t.sampled, t.errorSum / t.sampled, t.errorMax, t.errorBins[0], t.errorBins[1],
                         t.errorBins[2], t.errorBins[3], t.errorBins[4], t.errorBins[5], t.errorBins[6],
                         t.errorBins[7]);
        }
    }

    // ------------------------------------------------------------ helpers

    //! s = (p, z_0, ..., z_{n-2}) of the caller's state, values only.
    template <class FluidState>
    static void stateOf_(const FluidState& fs, StateVector& s)
    {
        s[0] = Opm::getValue(fs.pressure(FluidSystem::oilPhaseIdx));
        for (int i = 0; i + 1 < numComponents; ++i) {
            s[i + 1] = Opm::getValue(fs.moleFraction(i));
        }
    }

    //! The distance the chord and the records use: relative in p, absolute in z.
    static Scalar distance_(const StateVector& a, const StateVector& b)
    {
        Scalar d = std::abs(a[0] - b[0]) / std::max(std::abs(b[0]), Scalar{1});
        for (int i = 1; i < numStates; ++i) {
            d = std::max(d, std::abs(a[i] - b[i]));
        }
        return d;
    }

    /*!
     * \brief J = du/ds from the caller's derivatives of u and s, by least
     *        squares over the caller's variables (exact where s has
     *        independent derivatives, as for a simulator's primary variables).
     */
    template <class FluidState>
    static bool sensitivityOf_(const FluidState& fs, Sensitivity& J)
    {
        using ValueType = typename FluidState::ValueType;
        constexpr int numVars = ValueType::numVars;
        std::array<std::array<Scalar, numVars>, numStates> A;
        for (int m = 0; m < numVars; ++m) {
            A[0][m] = fs.pressure(FluidSystem::oilPhaseIdx).derivative(m);
            for (int i = 0; i + 1 < numComponents; ++i) {
                A[i + 1][m] = fs.moleFraction(i).derivative(m);
            }
        }
        // normal matrix A A^T, Cholesky
        std::array<std::array<Scalar, numStates>, numStates> G{};
        for (int a = 0; a < numStates; ++a) {
            for (int b = 0; b <= a; ++b) {
                Scalar v = 0;
                for (int m = 0; m < numVars; ++m) {
                    v += A[a][m] * A[b][m];
                }
                G[a][b] = v;
            }
        }
        for (int a = 0; a < numStates; ++a) {
            for (int b = 0; b <= a; ++b) {
                Scalar v = G[a][b];
                for (int k = 0; k < b; ++k) {
                    v -= G[a][k] * G[b][k];
                }
                if (a == b) {
                    if (!(v > 1e-300)) {
                        return false;
                    }
                    G[a][a] = std::sqrt(v);
                }
                else {
                    G[a][b] = v / G[b][b];
                }
            }
        }
        for (int j = 0; j < numAnswers; ++j) {
            const auto& u = j < numComponents
                ? fs.moleFraction(FluidSystem::oilPhaseIdx, j)
                : (j < 2 * numComponents ? fs.moleFraction(FluidSystem::gasPhaseIdx, j - numComponents)
                                         : fs.L());
            std::array<Scalar, numStates> r{};
            for (int a = 0; a < numStates; ++a) {
                Scalar v = 0;
                for (int m = 0; m < numVars; ++m) {
                    v += A[a][m] * u.derivative(m);
                }
                r[a] = v;
            }
            for (int a = 0; a < numStates; ++a) {
                Scalar v = r[a];
                for (int k = 0; k < a; ++k) {
                    v -= G[a][k] * r[k];
                }
                r[a] = v / G[a][a];
            }
            for (int a = numStates - 1; a >= 0; --a) {
                Scalar v = r[a];
                for (int k = a + 1; k < numStates; ++k) {
                    v -= G[k][a] * r[k];
                }
                r[a] = v / G[a][a];
            }
            for (int a = 0; a < numStates; ++a) {
                J[j * numStates + a] = r[a];
            }
        }
        return true;
    }

    //! Set the caller's x, y, L: values of the scalar answer, derivatives J ds.
    template <class FluidState>
    static void attach_(const ScalarFluidState& state, FluidState& fs, const Sensitivity& J)
    {
        using ValueType = typename FluidState::ValueType;
        constexpr int numVars = ValueType::numVars;
        std::array<std::array<Scalar, numVars>, numStates> A;
        for (int m = 0; m < numVars; ++m) {
            A[0][m] = fs.pressure(FluidSystem::oilPhaseIdx).derivative(m);
            for (int i = 0; i + 1 < numComponents; ++i) {
                A[i + 1][m] = fs.moleFraction(i).derivative(m);
            }
        }
        const auto make = [&](const Scalar value, const int j) {
            ValueType result = value;
            for (int m = 0; m < numVars; ++m) {
                Scalar d = 0;
                for (int a = 0; a < numStates; ++a) {
                    d += J[j * numStates + a] * A[a][m];
                }
                result.setDerivative(m, d);
            }
            return result;
        };
        for (int i = 0; i < numComponents; ++i) {
            fs.setMoleFraction(FluidSystem::oilPhaseIdx, i,
                               make(state.moleFraction(FluidSystem::oilPhaseIdx, i), i));
            fs.setMoleFraction(FluidSystem::gasPhaseIdx, i,
                               make(state.moleFraction(FluidSystem::gasPhaseIdx, i), numComponents + i));
        }
        fs.setLvalue(make(state.L(), 2 * numComponents));
    }

    //! Relative error of a cached J against the exact one, columns scaled to
    //! the state (p for the pressure column, 1 for the mole fractions).
    void compare_(const Sensitivity& Ja, const Sensitivity& Je, const StateVector& s)
    {
        Scalar num = 0, den = 0;
        for (int j = 0; j < numAnswers; ++j) {
            for (int a = 0; a < numStates; ++a) {
                const Scalar scale = a == 0 ? s[0] : Scalar{1};
                const Scalar d = (Ja[j * numStates + a] - Je[j * numStates + a]) * scale;
                const Scalar e = Je[j * numStates + a] * scale;
                num += d * d;
                den += e * e;
            }
        }
        const Scalar err = den > 0 ? std::sqrt(num / den) : (num > 0 ? 1.0 : 0.0);
        const Scalar lg = err > 0 ? std::log10(err) : -16.0;
        ++stats_.sampled;
        stats_.errorSum += lg;
        stats_.errorMax = std::max(stats_.errorMax, Scalar(err));
        int bin = 7;
        if (lg < -8) {
            bin = 0;
        }
        else if (lg < -6) {
            bin = 1;
        }
        else if (lg < -4) {
            bin = 2;
        }
        else if (lg < -3) {
            bin = 3;
        }
        else if (lg < -2) {
            bin = 4;
        }
        else if (lg < -1) {
            bin = 5;
        }
        else if (lg < 0) {
            bin = 6;
        }
        ++stats_.errorBins[bin];
    }

    // ------------------------------------------------------------ lattice

    struct Lattice
    {
        Scalar temperature = 0;
        unsigned eosRegionIdx = 0;
        std::unordered_map<std::uint64_t, Vertex> vertices;
        std::unordered_map<std::uint64_t, Box> boxes;
    };

    Lattice& lattice_(const Scalar T, const unsigned eosRegionIdx)
    {
        for (auto& l : lattices_) {
            if (l.temperature == T && l.eosRegionIdx == eosRegionIdx) {
                return l;
            }
        }
        lattices_.emplace_back();
        lattices_.back().temperature = T;
        lattices_.back().eosRegionIdx = eosRegionIdx;
        return lattices_.back();
    }

    static constexpr int bitsPerAxis = 64 / numAxes;

    static std::uint64_t key_(const std::array<int, numAxes>& index)
    {
        std::uint64_t k = 0;
        for (int a = 0; a < numAxes; ++a) {
            k = (k << bitsPerAxis) | std::uint64_t(index[a]);
        }
        return k;
    }

    //! The key of a record box: a hash of the index of the box of width
    //! 2 delta (in ln p and z) that holds s.
    static std::uint64_t recordKey_(const StateVector& s)
    {
        const Scalar width = 2 * Settings::get().delta;
        std::uint64_t k = 1469598103934665603ULL;
        for (int a = 0; a < numStates; ++a) {
            const Scalar coordinate = a == 0 ? std::log(s[0]) : s[a];
            const auto index = static_cast<std::int64_t>(std::floor(coordinate / width));
            k = (k ^ static_cast<std::uint64_t>(index)) * 1099511628211ULL;
        }
        return k;
    }

    static Location locate_(const StateVector& s)
    {
        const auto& settings = Settings::get();
        const int n = settings.intervals;
        Location loc;
        loc.inside = true;
        const Scalar lp = (std::log(s[0]) - std::log(settings.pMin))
            / (std::log(settings.pMax) - std::log(settings.pMin)) * n;
        std::array<Scalar, numAxes> a;
        a[0] = lp;
        for (int i = 1; i < numAxes; ++i) {
            a[i] = s[i] * n;
        }
        for (int i = 0; i < numAxes; ++i) {
            const Scalar f = std::floor(a[i]);
            if (!(f >= 0 && f <= n - 1) || n >= (1 << std::min(bitsPerAxis, 30))) {
                loc.inside = false;
                return loc;
            }
            loc.index[i] = int(f);
            loc.fraction[i] = a[i] - f;
        }
        return loc;
    }

    //! The exact flash at a lattice point, flashed the first time it is asked.
    template <class Flash>
    const Vertex& vertex_(Lattice& lattice,
                          const std::array<int, numAxes>& index,
                          const PTFlashMethod method,
                          const Scalar tolerance)
    {
        const std::uint64_t k = key_(index);
        auto it = lattice.vertices.find(k);
        if (it != lattice.vertices.end()) {
            return it->second;
        }
        const auto& settings = Settings::get();
        const int n = settings.intervals;
        Vertex v;
        std::array<Scalar, numComponents> z;
        Scalar sum = 0;
        for (int i = 0; i + 1 < numComponents; ++i) {
            z[i] = Scalar(index[i + 1]) / n;
            sum += z[i];
        }
        z[numComponents - 1] = 1 - sum;
        if (z[numComponents - 1] < -1e-12) {
            v.phase = Phase::Outside;
            return lattice.vertices.emplace(k, v).first->second;
        }
        sum = 0;
        for (auto& zi : z) {
            zi = std::max(zi, Scalar{1e-8});
            sum += zi;
        }
        const Scalar p = std::exp(std::log(settings.pMin)
                                  + Scalar(index[0]) / n * (std::log(settings.pMax) - std::log(settings.pMin)));
        ScalarFluidState fs;
        fs.setPressure(FluidSystem::oilPhaseIdx, p);
        fs.setPressure(FluidSystem::gasPhaseIdx, p);
        fs.setTemperature(lattice.temperature);
        for (int i = 0; i < numComponents; ++i) {
            fs.setMoleFraction(i, z[i] / sum);
        }
        for (int i = 0; i < numComponents; ++i) {
            fs.setKvalue(i, fs.wilsonK_(i, lattice.eosRegionIdx));
        }
        fs.setLvalue(-1);
        const auto t0 = std::chrono::steady_clock::now();
        try {
            const bool single = Flash::flash_solve_scalar(fs, method, tolerance, lattice.eosRegionIdx, 0);
            const Scalar L = fs.L();
            if (!single && L > 0 && L < 1) {
                v.phase = Phase::TwoPhase;
                for (int i = 0; i < numComponents; ++i) {
                    const Scalar x = fs.moleFraction(FluidSystem::oilPhaseIdx, i);
                    const Scalar y = fs.moleFraction(FluidSystem::gasPhaseIdx, i);
                    v.u[i] = x;
                    v.u[numComponents + i] = y;
                    v.lnK[i] = std::log(std::max(y, Scalar{1e-300}) / std::max(x, Scalar{1e-300}));
                }
                v.u[2 * numComponents] = L;
            }
            else {
                v.phase = Phase::Single;
            }
        }
        catch (...) {
            v.phase = Phase::Failed;
            ++stats_.vertexFailures;
        }
        stats_.vertexSeconds += std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        ++stats_.vertices;
        return lattice.vertices.emplace(k, v).first->second;
    }

    /*!
     * \brief The corners of the interpolant and their weights' structure:
     *        all 2^d corners (multilinear) up to four axes, else the d + 1
     *        vertices of the Kuhn simplex that holds the state.
     *
     * Fills \p corners and returns false where a corner is not two-phase.
     */
    template <class Flash>
    bool corners_(Lattice& lattice,
                  const Location& loc,
                  std::vector<const Vertex*>& corners,
                  std::array<int, numAxes>& order,
                  const PTFlashMethod method,
                  const Scalar tolerance)
    {
        corners.clear();
        if constexpr (numAxes <= 4) {
            for (int c = 0; c < (1 << numAxes); ++c) {
                std::array<int, numAxes> idx = loc.index;
                for (int a = 0; a < numAxes; ++a) {
                    idx[a] += (c >> a) & 1;
                }
                const Vertex& v = vertex_<Flash>(lattice, idx, method, tolerance);
                if (v.phase != Phase::TwoPhase) {
                    return false;
                }
                corners.push_back(&v);
            }
        }
        else {
            for (int a = 0; a < numAxes; ++a) {
                order[a] = a;
            }
            std::sort(order.begin(), order.end(),
                      [&](int a, int b) { return loc.fraction[a] > loc.fraction[b]; });
            std::array<int, numAxes> idx = loc.index;
            for (int j = 0; j <= numAxes; ++j) {
                if (j > 0) {
                    idx[order[j - 1]] += 1;
                }
                const Vertex& v = vertex_<Flash>(lattice, idx, method, tolerance);
                if (v.phase != Phase::TwoPhase) {
                    return false;
                }
                corners.push_back(&v);
            }
        }
        return true;
    }

    //! Value and gradient (per lattice unit) of a corner quantity.
    template <class Get>
    static Scalar interpolate_(const Location& loc,
                               const std::vector<const Vertex*>& corners,
                               const std::array<int, numAxes>& order,
                               const Get& get,
                               std::array<Scalar, numAxes>* gradient)
    {
        if constexpr (numAxes <= 4) {
            Scalar value = 0;
            if (gradient) {
                gradient->fill(0);
            }
            for (int c = 0; c < (1 << numAxes); ++c) {
                const Scalar fc = get(*corners[c]);
                Scalar w = 1;
                for (int a = 0; a < numAxes; ++a) {
                    w *= ((c >> a) & 1) ? loc.fraction[a] : 1 - loc.fraction[a];
                }
                value += w * fc;
                if (gradient) {
                    for (int a = 0; a < numAxes; ++a) {
                        Scalar wa = ((c >> a) & 1) ? 1 : -1;
                        for (int b = 0; b < numAxes; ++b) {
                            if (b != a) {
                                wa *= ((c >> b) & 1) ? loc.fraction[b] : 1 - loc.fraction[b];
                            }
                        }
                        (*gradient)[a] += wa * fc;
                    }
                }
            }
            return value;
        }
        else {
            Scalar value = get(*corners[0]);
            for (int j = 1; j <= numAxes; ++j) {
                const Scalar step = get(*corners[j]) - get(*corners[j - 1]);
                value += step * loc.fraction[order[j - 1]];
                if (gradient) {
                    (*gradient)[order[j - 1]] = step;
                }
            }
            return value;
        }
    }

    //! Idea 0: J from the slopes of the interpolant of the corner answers.
    template <class Flash>
    bool tableSlopes_(const ScalarFluidState& state,
                      const StateVector& s,
                      Sensitivity& J,
                      const PTFlashMethod method,
                      const Scalar tolerance,
                      const unsigned eosRegionIdx)
    {
        const Location loc = locate_(s);
        if (!loc.inside) {
            ++stats_.tableOutside;
            return false;
        }
        Lattice& lattice = lattice_(state.temperature(0), eosRegionIdx);
        std::array<int, numAxes> order{};
        if (!corners_<Flash>(lattice, loc, corners_scratch_, order, method, tolerance)) {
            ++stats_.tableNotTwoPhase;
            return false;
        }
        const auto& settings = Settings::get();
        const Scalar n = settings.intervals;
        const Scalar dlnp = (std::log(settings.pMax) - std::log(settings.pMin)) / n;
        std::array<Scalar, numAxes> g;
        for (int j = 0; j < numAnswers; ++j) {
            interpolate_(loc, corners_scratch_, order, [j](const Vertex& v) { return v.u[j]; }, &g);
            J[j * numStates + 0] = g[0] / dlnp / s[0];
            for (int a = 1; a < numAxes; ++a) {
                J[j * numStates + a] = g[a] * n;
            }
        }
        return true;
    }

    //! Ideas 1 and 3: keep an exact derivative pass as a record of its box.
    void addRecord_(const ScalarFluidState& state,
                    const StateVector& s,
                    const Sensitivity& J,
                    const int cell,
                    const unsigned eosRegionIdx)
    {
        Lattice& lattice = lattice_(state.temperature(0), eosRegionIdx);
        Box& box = lattice.boxes[recordKey_(s)];
        Record& r = box.records[box.next];
        r.s = s;
        r.J = J;
        r.cell = cell;
        for (int i = 0; i < numComponents; ++i) {
            r.u[i] = state.moleFraction(FluidSystem::oilPhaseIdx, i);
            r.u[numComponents + i] = state.moleFraction(FluidSystem::gasPhaseIdx, i);
        }
        r.u[2 * numComponents] = state.L();
        box.next = (box.next + 1) % maxRecordsPerBox;
        box.count = std::min(box.count + 1, maxRecordsPerBox);
        ++stats_.records;
    }

    //! Idea 3: the inverse-square-distance blend of the J of the records
    //! within delta.
    bool recordBlend_(const ScalarFluidState& state,
                      const StateVector& s,
                      const int cell,
                      const unsigned eosRegionIdx,
                      Sensitivity& J)
    {
        Lattice& lattice = lattice_(state.temperature(0), eosRegionIdx);
        const auto it = lattice.boxes.find(recordKey_(s));
        if (it == lattice.boxes.end()) {
            return false;
        }
        const Scalar delta = Settings::get().delta;
        Scalar wsum = 0;
        bool foreign = false;
        J.fill(0);
        for (int k = 0; k < it->second.count; ++k) {
            const Record& r = it->second.records[k];
            const Scalar d = distance_(s, r.s);
            if (d > delta) {
                continue;
            }
            const Scalar w = 1 / (d * d + 1e-24);
            for (int m = 0; m < numAnswers * numStates; ++m) {
                J[m] += w * r.J[m];
            }
            wsum += w;
            foreign = foreign || r.cell != cell;
        }
        if (wsum == 0) {
            return false;
        }
        for (auto& v : J) {
            v /= wsum;
        }
        if (foreign) {
            ++stats_.recordForeign;
        }
        return true;
    }

    //! The start K of ideas 2 (table) and 1 (record).
    template <class Flash>
    bool seedK_(const ScalarFluidState& state,
                const PTFlashMethod method,
                const Scalar tolerance,
                const unsigned eosRegionIdx,
                ComponentVector& K)
    {
        const auto& settings = Settings::get();
        StateVector s;
        stateOf_(state, s);
        if (settings.seed == Settings::Seed::Table) {
            const Location loc = locate_(s);
            if (!loc.inside) {
                return false;
            }
            Lattice& lattice = lattice_(state.temperature(0), eosRegionIdx);
            std::array<int, numAxes> order{};
            if (!corners_<Flash>(lattice, loc, corners_scratch_, order, method, tolerance)) {
                return false;
            }
            for (int i = 0; i < numComponents; ++i) {
                K[i] = std::exp(
                    interpolate_(loc, corners_scratch_, order, [i](const Vertex& v) { return v.lnK[i]; }, nullptr));
            }
            return true;
        }
        // the nearer of the nearest record of the box and the cell's own last
        // record, moved to the state to first order
        const StateVector* rs = nullptr;
        const AnswerVector* ru = nullptr;
        const Sensitivity* rJ = nullptr;
        Scalar bestDistance = std::numeric_limits<Scalar>::max();
        Lattice& lattice = lattice_(state.temperature(0), eosRegionIdx);
        const auto it = lattice.boxes.find(recordKey_(s));
        if (it != lattice.boxes.end()) {
            for (int k = 0; k < it->second.count; ++k) {
                const Record& r = it->second.records[k];
                const Scalar d = distance_(s, r.s);
                if (d < bestDistance) {
                    bestDistance = d;
                    rs = &r.s;
                    ru = &r.u;
                    rJ = &r.J;
                }
            }
        }
        const Scope* scope = Scope::current();
        if (scope && scope->cell().hasAnchor) {
            const Cell& cell = scope->cell();
            const Scalar d = distance_(s, cell.anchor);
            if (d <= bestDistance) {
                bestDistance = d;
                rs = &cell.anchor;
                ru = &cell.answer;
                rJ = &cell.sensitivity;
            }
            else {
                ++stats_.seedForeign;
            }
        }
        if (!rs) {
            return false;
        }
        AnswerVector u = *ru;
        for (int j = 0; j < numAnswers; ++j) {
            for (int a = 0; a < numStates; ++a) {
                u[j] += (*rJ)[j * numStates + a] * (s[a] - (*rs)[a]);
            }
        }
        for (int i = 0; i < numComponents; ++i) {
            const Scalar x = u[i];
            const Scalar y = u[numComponents + i];
            if (!(x > 0 && y > 0)) {
                // the prediction left the simplex: the record's own ratios
                K[i] = (*ru)[numComponents + i] / (*ru)[i];
            }
            else {
                K[i] = y / x;
            }
        }
        return true;
    }

    //! ||ln(x phi_L) - ln(y phi_V)||_inf of the split K gives at the state's z.
    static Scalar fugacityResidual_(const ScalarFluidState& state, const ComponentVector& K, const unsigned eosRegionIdx)
    {
        ComponentVector z;
        for (int i = 0; i < numComponents; ++i) {
            z[i] = state.moleFraction(i);
        }
        Scalar L;
        try {
            L = RachfordRice::solve(K, z, 0);
        }
        catch (...) {
            return std::numeric_limits<Scalar>::max();
        }
        if (!(L > 0 && L < 1)) {
            return std::numeric_limits<Scalar>::max();
        }
        ScalarFluidState fs = state;
        Scalar sx = 0, sy = 0;
        for (int i = 0; i < numComponents; ++i) {
            const Scalar x = z[i] / (L + (1 - L) * K[i]);
            sx += x;
            sy += K[i] * x;
        }
        for (int i = 0; i < numComponents; ++i) {
            const Scalar x = z[i] / (L + (1 - L) * K[i]);
            fs.setMoleFraction(FluidSystem::oilPhaseIdx, i, x / sx);
            fs.setMoleFraction(FluidSystem::gasPhaseIdx, i, K[i] * x / sy);
        }
        fs.setLvalue(L);
        using ParamCache = typename FluidSystem::template ParameterCache<Scalar>;
        ParamCache cache(eosRegionIdx);
        cache.updatePhase(fs, FluidSystem::oilPhaseIdx);
        cache.updatePhase(fs, FluidSystem::gasPhaseIdx);
        Scalar r = 0;
        for (int i = 0; i < numComponents; ++i) {
            const Scalar fl = std::log(fs.moleFraction(FluidSystem::oilPhaseIdx, i))
                + std::log(FluidSystem::fugacityCoefficient(fs, cache, FluidSystem::oilPhaseIdx, i))
                + std::log(fs.pressure(FluidSystem::oilPhaseIdx));
            const Scalar fv = std::log(fs.moleFraction(FluidSystem::gasPhaseIdx, i))
                + std::log(FluidSystem::fugacityCoefficient(fs, cache, FluidSystem::gasPhaseIdx, i))
                + std::log(fs.pressure(FluidSystem::gasPhaseIdx));
            r = std::max(r, std::abs(fl - fv));
        }
        return r;
    }

    /*!
     * \brief Whether the converged split has a lower Gibbs energy than the
     *        feed in either phase's root: a proof that the feed is unstable,
     *        so that the stability test the split skipped would not have
     *        found it single-phase.
     */
    static bool splitBelowFeed_(const ScalarFluidState& state, const unsigned eosRegionIdx)
    {
        using ParamCache = typename FluidSystem::template ParameterCache<Scalar>;
        ScalarFluidState fs = state;
        ParamCache cache(eosRegionIdx);
        cache.updatePhase(fs, FluidSystem::oilPhaseIdx);
        cache.updatePhase(fs, FluidSystem::gasPhaseIdx);
        const Scalar L = fs.L();
        Scalar gsplit = 0;
        for (int i = 0; i < numComponents; ++i) {
            const Scalar x = fs.moleFraction(FluidSystem::oilPhaseIdx, i);
            const Scalar y = fs.moleFraction(FluidSystem::gasPhaseIdx, i);
            if (x > 0) {
                gsplit += L * x
                    * (std::log(x) + std::log(FluidSystem::fugacityCoefficient(fs, cache, FluidSystem::oilPhaseIdx, i)));
            }
            if (y > 0) {
                gsplit += (1 - L) * y
                    * (std::log(y) + std::log(FluidSystem::fugacityCoefficient(fs, cache, FluidSystem::gasPhaseIdx, i)));
            }
        }
        // the feed in both slots: its two roots
        for (int i = 0; i < numComponents; ++i) {
            fs.setMoleFraction(FluidSystem::oilPhaseIdx, i, state.moleFraction(i));
            fs.setMoleFraction(FluidSystem::gasPhaseIdx, i, state.moleFraction(i));
        }
        ParamCache feed(eosRegionIdx);
        feed.updatePhase(fs, FluidSystem::oilPhaseIdx);
        feed.updatePhase(fs, FluidSystem::gasPhaseIdx);
        Scalar gl = 0, gv = 0;
        for (int i = 0; i < numComponents; ++i) {
            const Scalar z = state.moleFraction(i);
            if (z > 0) {
                gl += z * (std::log(z) + std::log(FluidSystem::fugacityCoefficient(fs, feed, FluidSystem::oilPhaseIdx, i)));
                gv += z * (std::log(z) + std::log(FluidSystem::fugacityCoefficient(fs, feed, FluidSystem::gasPhaseIdx, i)));
            }
        }
        const Scalar gfeed = std::min(gl, gv);
        return gsplit < gfeed - 1e-12 * (1 + std::abs(gfeed));
    }

private:
    Statistics stats_;
    std::vector<Lattice> lattices_;
    std::vector<const Vertex*> corners_scratch_;
};

} // namespace Opm

#endif // OPM_PTFLASH_CACHE_HPP
