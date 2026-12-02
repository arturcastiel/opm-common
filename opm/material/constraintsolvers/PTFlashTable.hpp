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
 * \brief An on-demand table of P-T flash results on a uniform mesh of the
 *        state space, in the manner of operator-based linearization.
 *
 * The state (p, T, z) is mapped to the axes (ln p, 1/T, z without one
 * dependent component). Each axis is cut into intervals of equal width, so
 * the state space is a lattice of hypercubes ("cells") with 2^d vertices,
 * d = numComponents + 1. A vertex is flashed exactly the first time a cell
 * that has it is visited, and both vertices and cells are kept in hash maps
 * for the rest of the run. Inside a cell whose vertices are all two-phase,
 * ln K is the multilinear interpolant of the vertex values. From four
 * components on, the d + 1 vertices of the Kuhn simplex that holds the state
 * are used instead (no cell store), as open-DARTS does for many dimensions.
 * Over (ln p, 1/T) the Wilson estimate of ln K is linear, so the
 * interpolation error there comes only from the non-ideal part of ln K.
 *
 * Reference: D.V. Voskov, Operator-based linearization approach for modeling
 * of multiphase multi-component flow in porous media, J. Comput. Phys. 337
 * (2017); M. Khait and D.V. Voskov, Adaptive parameterization for solving of
 * thermal/compositional nonlinear flow and transport with buoyancy, SPE J. 23
 * (2018).
 *
 * PTFlash consults the table when PTFlashApproximations::get().table is not
 * Off, for a flash without a split from an earlier flash (L outside (0, 1);
 * with PTFlashApproximations::warmStartFromTable, for every flash):
 * - Exact: in an all-two-phase cell the interpolated K start the split and
 *   the stability test is skipped; a split that does not converge to a
 *   distinct interior split is redone by the flash without the table.
 * - Skip: as Exact, and in a cell whose vertices are all single-phase with
 *   one label the answer is single-phase, without a stability test.
 * - Approximate: in an all-two-phase cell the answer is Rachford-Rice on the
 *   interpolated K (with an acceptance test on its fugacities, if asked);
 *   in a cell whose vertices are all single-phase with one label the answer
 *   is single-phase; elsewhere the flash without the table.
 * - Seed: a split from the interpolated K of an all-two-phase or boundary
 *   cell is kept only where its Gibbs energy is below the feed's, which
 *   proves the feed unstable; every other state runs the stability test,
 *   each trial phase started where that trial ended at the single-phase
 *   vertices of its cell (or from the interpolated K of a two-phase cell).
 *   The trials still decide: a started trial that collapses onto the feed
 *   is grown again from the incoming ratios.
 * - Margin: as Seed, and a cell whose vertices are all single-phase with one
 *   label, each found stable by a stability test whose trials ended clear of
 *   instability (see Starts::clearlyStable), answers single-phase without a
 *   test, with Li's label at the state, which has to be the vertices'.
 *
 * Every single-phase vertex found stable by a stability test keeps how its
 * trials ended: for each trial that reached a stationary point away from
 * the feed, the ratios there and the tangent-plane distance -ln S of that
 * point; and Michelsen's critical distance of the vertex's feed.
 *
 * With negative-flash vertices (PTFlashApproximations::negativeFlash), a
 * cell whose vertices are partly two-phase and partly single-phase is kept as
 * a boundary cell when every single-phase vertex has a negative flash: a
 * split with L outside [0, 1] that continues the tie-lines of the two-phase
 * region across its boundary (Whitson and Michelsen 1989). ln K then
 * interpolates over the whole cell, and Rachford-Rice at the state's own
 * composition places the boundary inside it.
 *
 * A box none of whose first PTFlashApproximations::giveUpQueries queries the
 * table answered (all went on to the flash) is not asked again: its later
 * queries go to the flash after one hash lookup. That bookkeeping, and the
 * statistics, are per thread.
 *
 * One table serves every thread of the process (PTFlashApproximations::shared,
 * the default; otherwise one per thread). Vertices and cells are written
 * once, under a lock, and never changed afterwards, except for the negative
 * flash of a vertex, which is set once; each thread reads cells through a
 * cache of its own, without a lock. A fluid of other parameters (another
 * equation-of-state region) gets a store of its own.
 */
#ifndef OPM_PTFLASH_TABLE_HPP
#define OPM_PTFLASH_TABLE_HPP

#include <opm/material/constraintsolvers/PTFlashApproximations.hpp>

#include <algorithm>
#include <array>
#include <atomic>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <limits>
#include <memory>
#include <mutex>
#include <numeric>
#include <shared_mutex>
#include <unordered_map>
#include <vector>

namespace Opm {

/*!
 * \brief The vertex and cell stores of one fluid system.
 */
template <class Scalar, class FluidSystem>
class PTFlashTable
{
public:
    static constexpr int numComponents = FluidSystem::numComponents;
    //! ln p, 1/T and every mole fraction but the dependent one
    static constexpr int numAxes = numComponents + 1;
    static constexpr int numCorners = 1 << numAxes;
    static_assert(numAxes <= 16, "the lattice key packs at most 16 axes");

    //! Unused: a cell that stopped flashing its corners once it could not be used.
    //! Boundary: two-phase and single-phase vertices, all with a split.
    enum class Phase : std::uint8_t { Failed, TwoPhase, Liquid, Vapour, Mixed, Unused, Boundary };

    //! Whether a single-phase vertex has a negative flash; not tried until a
    //! boundary cell needs it.
    enum class Split : std::uint8_t { Unknown, Yes, No };

    //! How the two trial phases of a stability test ended, the vapour-like
    //! one first.
    struct Trials
    {
        //! The trial ended at a stationary point away from the feed.
        std::array<bool, 2> stationary{};
        //! The tangent-plane distance of that point, -ln S.
        std::array<Scalar, 2> distance{};
        //! ln K of the trial there (W = K z for the vapour-like trial, W = z / K
        //! for the liquid-like one).
        std::array<std::array<Scalar, numComponents>, 2> lnK{};
    };

    //! An exact flash at a lattice point. L and ln K hold the split of a
    //! two-phase vertex, or the negative flash of a single-phase one.
    struct Vertex
    {
        Phase phase = Phase::Failed;
        Split negative = Split::Unknown;
        Scalar L = 0.0;
        std::array<Scalar, numComponents> lnK{};
        //! Single-phase by a stability test (Seed and Margin modes), not by a
        //! negative-flash endpoint; then trials and criticalDistance are set.
        bool tested = false;
        Trials trials{};
        //! Michelsen's critical distance of the vertex's feed.
        Scalar criticalDistance = 0.0;

        bool hasSplit() const
        {
            return phase == Phase::TwoPhase || negative == Split::Yes;
        }
    };

    /*!
     * \brief Where the stability test of a state starts, and whether its
     *        cell is clear of instability (Seed and Margin modes).
     */
    struct Starts
    {
        //! Per trial (vapour-like first): a start, and its ln K.
        std::array<bool, 2> trial{};
        std::array<std::array<Scalar, numComponents>, 2> lnK{};
        //! Every vertex single-phase with one label by a stability test,
        //! every trial either at a stationary point at every vertex, at
        //! least PTFlashApproximations::tpdMargin and spreadFactor times its
        //! spread over the vertices from the feed, or collapsed at every
        //! vertex, and then every critical distance at least criticalMargin.
        bool clearlyStable = false;
        //! The smallest tangent-plane distance of a trial's stationary point
        //! and the smallest critical distance over the vertices (infinite
        //! where there is none).
        Scalar distance = std::numeric_limits<Scalar>::infinity();
        Scalar criticalDistance = std::numeric_limits<Scalar>::infinity();
    };

    //! What a query led to, for the statistics.
    enum class Outcome : std::uint8_t {
        TwoPhaseStart,  //!< all-two-phase vertices: split from the table's K, kept
        TwoPhaseRetry,  //!< all-two-phase vertices: that split not kept
        SinglePhase,    //!< all-single-phase vertices: answered single-phase
        BoundarySplit,  //!< boundary cell, interior L: split kept
        BoundaryRetry,  //!< boundary cell, interior L: split not kept
        BoundarySingle, //!< boundary cell, L beyond the margin: single-phase, no test
        BoundaryBand,   //!< boundary cell, L inside the margin: the flash
        Flash,          //!< any other: the flash without the table
        MarginSingle,   //!< all vertices clearly stable: single-phase, no test
        Seeded,         //!< the flash, its stability test started from the table
        Count
    };

    //! A hypercube: the common phase state of its vertices, Mixed when they
    //! differ, Failed when one cannot be flashed; ln K of every corner
    //! (corner-major) when all are two-phase or it is a boundary cell. In the
    //! Seed and Margin modes also the trials of its single-phase corners.
    struct Cell
    {
        Phase phase = Phase::Failed;
        std::vector<Scalar> lnK;
        //! Per corner: bit 0 the vapour-like, bit 1 the liquid-like trial
        //! ended at a stationary point; their ln K corner-major.
        std::vector<std::uint8_t> trialFlags;
        std::vector<Scalar> trialLnK;
        bool clearlyStable = false;
        Scalar distance = std::numeric_limits<Scalar>::infinity();
        Scalar criticalDistance = std::numeric_limits<Scalar>::infinity();
        //! Every corner tested single-phase with one label and both trials
        //! collapsed (the shadow-region rule's remote region), with the
        //! corners' critical distances.
        bool remote = false;
        std::vector<Scalar> critical;
    };

    //! A state's cell and its position inside it, each fraction in [0, 1).
    struct Location
    {
        std::array<int, numAxes> index{};
        std::array<Scalar, numAxes> fraction{};
    };

    //! What the queries of a box led to, see note().
    struct Usage
    {
        std::uint32_t queries = 0;
        std::uint32_t answered = 0;
        bool givenUp = false;
    };

    //! The work and use counters of one thread.
    struct Counters
    {
        long queries = 0;
        long hits = 0;
        long vertexFlashes = 0;
        long negativeFlashes = 0;
        long givenUpQueries = 0;
        std::array<long, static_cast<int>(Outcome::Count)> outcomes{};

        void add(const Counters& other)
        {
            queries += other.queries;
            hits += other.hits;
            vertexFlashes += other.vertexFlashes;
            negativeFlashes += other.negativeFlashes;
            givenUpQueries += other.givenUpQueries;
            for (std::size_t o = 0; o < outcomes.size(); ++o) {
                outcomes[o] += other.outcomes[o];
            }
        }
    };

    //! The last query of the calling thread, for tools.
    struct LastQuery
    {
        Outcome outcome = Outcome::Flash;
        Phase phase = Phase::Failed;
        Starts starts{};
    };

    //! The table of the process (shared) or of the calling thread.
    static PTFlashTable& get()
    {
        if (PTFlashApproximations::get().shared) {
            return sharedTable();
        }
        static thread_local PTFlashTable table;
        return table;
    }

    PTFlashTable() = default;

    ~PTFlashTable()
    {
        report();
        // Only a table of one thread ends; its thread's state lets go of it.
        std::lock_guard<std::mutex> lock(storesMutex_);
        for (ThreadState* ts : threads_) {
            ts->owner = nullptr;
            ts->store = nullptr;
            ts->clearCaches();
        }
        threads_.clear();
    }

    PTFlashTable(const PTFlashTable&) = delete;
    PTFlashTable& operator=(const PTFlashTable&) = delete;

    /*!
     * \brief Empties the table at the next flash, which also reads the
     *        settings again. Not while another thread uses the table.
     */
    void reset()
    {
        ThreadState& ts = threadState();
        std::lock_guard<std::mutex> lock(storesMutex_);
        stores_.clear();
        generation_.fetch_add(1, std::memory_order_acq_rel);
        ts.clearCaches();
        ts.store = nullptr;
        ts.generation = generation_.load(std::memory_order_acquire);
    }

    //! Whether the calling thread is flashing vertices; their flashes must
    //! not use the table.
    bool building() const
    {
        return threadStateOf().building;
    }

    //! The last query of the calling thread; its outcome is Outcome::Count
    //! when none was noted since forget().
    static const LastQuery& lastQuery()
    {
        return threadStateOf().last;
    }

    //! Marks the calling thread's last query as none, for tools.
    static void forget()
    {
        threadStateOf().last = LastQuery{Outcome::Count};
    }

    /*!
     * \brief Starts that a caller gives the stability tests of the calling
     *        thread's flashes without a split (L outside (0, 1)) while the
     *        table is off or has none, until it gives nullptr; such as a
     *        table over other axes (pressure and enthalpy) for the P-T
     *        flashes of a P-H flash. The trials still decide, as with the
     *        table's own starts.
     */
    static void useStarts(const Starts* starts)
    {
        externalStarts_() = starts;
    }

    static const Starts* externalStarts()
    {
        return externalStarts_();
    }

    /*!
     * \brief A cheap hash of the fluid a vertex flash depends on: the
     *        equation of state and the component parameters.
     *
     * Not the method or the tolerance of the call: the table gives starts
     * and phase states, and every answer is converged by the caller's
     * method. A simulator that flashes its cells and its wells with
     * different methods keeps one table.
     */
    static std::uint64_t fingerprint(unsigned eosRegionIdx)
    {
        std::uint64_t h = 0x9e3779b97f4a7c15ull;
        const auto mix = [&h](Scalar v) {
            std::uint64_t bits = 0;
            const double d = static_cast<double>(v);
            std::memcpy(&bits, &d, sizeof(bits));
            h = mix64(h ^ bits);
        };
        mix(static_cast<Scalar>(eosRegionIdx));
        mix(static_cast<Scalar>(static_cast<int>(FluidSystem::eosType(eosRegionIdx))));
        for (unsigned i = 0; i < numComponents; ++i) {
            mix(FluidSystem::criticalTemperature(i, eosRegionIdx));
            mix(FluidSystem::criticalPressure(i, eosRegionIdx));
            mix(FluidSystem::acentricFactor(i, eosRegionIdx));
            for (unsigned j = 0; j < i; ++j) {
                mix(FluidSystem::interactionCoefficient(i, j, eosRegionIdx));
            }
        }
        return h;
    }

    /*!
     * \brief Selects the store of a fluid for the calling thread's queries,
     *        made at its first use, which takes the largest component of the
     *        state as the dependent one.
     */
    template <class Composition>
    void prepare(std::uint64_t fingerprint, const Composition& z)
    {
        ThreadState& ts = threadState();
        if (ts.store != nullptr && ts.store->fingerprint == fingerprint) {
            return;
        }
        Store* store = nullptr;
        {
            std::lock_guard<std::mutex> lock(storesMutex_);
            for (const auto& s : stores_) {
                if (s->fingerprint == fingerprint) {
                    store = s.get();
                }
            }
            if (store == nullptr) {
                stores_.push_back(std::make_unique<Store>());
                store = stores_.back().get();
                initialize(*store, fingerprint, z);
            }
        }
        ts.clearCaches();
        ts.store = store;
    }

    //! The cell of a state; false outside the range of the lattice key.
    template <class Composition>
    bool locate(Scalar p, Scalar T, const Composition& z, Location& location)
    {
        ThreadState& ts = threadState();
        const Store& store = *ts.store;
        ++ts.counters.queries;
        std::array<Scalar, numAxes> u;
        u[0] = std::log(p);
        u[1] = 1.0 / T;
        for (int c = 0, a = 2; c < numComponents; ++c) {
            if (c != store.dependent) {
                u[a++] = z[c];
            }
        }
        for (int a = 0; a < numAxes; ++a) {
            const Scalar s = (u[a] - store.origin[a]) / store.step[a];
            if (!std::isfinite(s)) {
                return false;
            }
            const Scalar f = std::floor(s);
            if (f < -keyOffset || f >= keyOffset - 1) {
                return false;
            }
            location.index[a] = static_cast<int>(f);
            location.fraction[a] = s - f;
        }
        return true;
    }

    template <class VertexFlash, class NegativeFlash, class Useful>
    Phase evaluate(const Location& location, const VertexFlash& flash,
                   const NegativeFlash& negativeFlash, const Useful& useful,
                   std::array<Scalar, numComponents>& lnK)
    {
        return evaluate(location, flash, negativeFlash, useful, lnK, nullptr);
    }

    /*!
     * \brief The phase state of the vertices that interpolate a state and,
     *        when they are all two-phase or form a boundary, the
     *        interpolated ln K; with \p starts, also the starts of its
     *        stability test and whether its cell is clearly stable.
     *
     * The vertices are the 2^d corners of the cell (multilinear), or the
     * d + 1 corners of the Kuhn simplex that holds the state: with the
     * fractions sorted, f_(1) >= ... >= f_(d), the simplex walks from the
     * lower corner one step along each axis in that order, and the weights
     * are 1 - f_(1), f_(1) - f_(2), ..., f_(d).
     */
    template <class VertexFlash, class NegativeFlash, class Useful>
    Phase evaluate(const Location& location, const VertexFlash& flash,
                   const NegativeFlash& negativeFlash, const Useful& useful,
                   std::array<Scalar, numComponents>& lnK, Starts* starts)
    {
        ThreadState& ts = threadState();
        ts.current = nullptr;
        if (starts != nullptr) {
            *starts = Starts{};
        }
        if (ts.store->giveUp > 0) {
            Usage& usage = ts.usage[pack(location.index)];
            if (usage.givenUp) {
                ++ts.counters.givenUpQueries;
                return Phase::Unused;
            }
            ts.current = &usage;
        }
        if (!ts.store->simplex) {
            const Cell& c = cell(location, flash, negativeFlash, useful);
            if (c.phase == Phase::TwoPhase || c.phase == Phase::Boundary) {
                interpolate(c, location, lnK);
            }
            if (starts != nullptr) {
                cellStarts(c, location, *starts);
            }
            return c.phase;
        }
        if (ts.store->negative) {
            return evaluateSimplexWithBoundary(location, flash, negativeFlash, useful, lnK, starts);
        }
        std::array<int, numAxes> order;
        for (int a = 0; a < numAxes; ++a) {
            order[a] = a;
        }
        std::sort(order.begin(), order.end(), [&location](int a, int b) {
            return location.fraction[a] > location.fraction[b];
        });
        std::array<int, numAxes> index = location.index;
        Phase phase = Phase::Failed;
        bool present = true;
        lnK.fill(0.0);
        ts.building = true;
        for (int k = 0; k <= numAxes; ++k) {
            if (k > 0) {
                ++index[order[k - 1]];
            }
            const Scalar weight = k == 0 ? 1.0 - location.fraction[order[0]]
                : (k == numAxes ? location.fraction[order[k - 1]]
                                : location.fraction[order[k - 1]] - location.fraction[order[k]]);
            const Vertex& v = threadVertex(index, flash, &present);
            if (k == 0) {
                phase = v.phase;
            }
            else if (v.phase != phase) {
                phase = (v.phase == Phase::Failed || phase == Phase::Failed) ? Phase::Failed : Phase::Mixed;
            }
            if (phase == Phase::Failed || phase == Phase::Mixed) {
                break;
            }
            if (!useful(phase)) {
                phase = Phase::Unused;
                break;
            }
            for (int c = 0; c < numComponents; ++c) {
                lnK[c] += weight * v.lnK[c];
            }
        }
        ts.building = false;
        ts.counters.hits += present;
        return phase;
    }

    /*!
     * \brief The cell at a location, built on first use.
     *
     * \param flash returns the Vertex of an exact flash at (p, T, z).
     * \param useful whether a cell of the phase state would be used; a cell
     *        stops flashing its corners once it cannot be.
     */
    template <class VertexFlash, class NegativeFlash, class Useful>
    const Cell& cell(const Location& location, const VertexFlash& flash,
                     const NegativeFlash& negativeFlash, const Useful& useful)
    {
        ThreadState& ts = threadState();
        Store& store = *ts.store;
        const std::uint64_t key = pack(location.index);
        if (const auto cached = ts.cells.find(key); cached != ts.cells.end()) {
            ++ts.counters.hits;
            return *cached->second;
        }
        {
            std::shared_lock<std::shared_mutex> lock(store.mutex);
            const auto found = store.cells.find(key);
            if (found != store.cells.end()) {
                ++ts.counters.hits;
                ts.cells.emplace(key, &found->second);
                return found->second;
            }
        }
        Cell cell;
        std::array<Vertex, numCorners> corners;
        std::array<std::array<int, numAxes>, numCorners> indices{};
        ts.building = true;
        if (store.negative) {
            for (int corner = 0; corner < numCorners; ++corner) {
                indices[corner] = location.index;
                for (int a = 0; a < numAxes; ++a) {
                    indices[corner][a] += (corner >> a) & 1;
                }
                corners[corner] = sharedVertex(indices[corner], flash);
            }
            std::array<Vertex*, numCorners> pointers;
            for (int corner = 0; corner < numCorners; ++corner) {
                pointers[corner] = &corners[corner];
            }
            const auto distance = [](int a, int b) { return std::popcount(static_cast<unsigned>(a ^ b)); };
            cell.phase = classify(pointers, indices, distance, negativeFlash);
            if (cell.phase != Phase::Boundary && cell.phase != Phase::Mixed
                && cell.phase != Phase::Failed && !useful(cell.phase)) {
                cell.phase = Phase::Unused;
            }
        }
        else {
            for (int corner = 0; corner < numCorners; ++corner) {
                indices[corner] = location.index;
                for (int a = 0; a < numAxes; ++a) {
                    indices[corner][a] += (corner >> a) & 1;
                }
                corners[corner] = sharedVertex(indices[corner], flash);
                const Vertex& v = corners[corner];
                if (corner == 0) {
                    cell.phase = v.phase;
                }
                else if (v.phase != cell.phase) {
                    cell.phase = (v.phase == Phase::Failed || cell.phase == Phase::Failed)
                        ? Phase::Failed : Phase::Mixed;
                }
                if (cell.phase == Phase::Failed || cell.phase == Phase::Mixed) {
                    break;
                }
                if (!useful(cell.phase)) {
                    cell.phase = Phase::Unused;
                    break;
                }
            }
        }
        ts.building = false;
        if (cell.phase == Phase::TwoPhase || cell.phase == Phase::Boundary) {
            cell.lnK.resize(numCorners * numComponents);
            for (int corner = 0; corner < numCorners; ++corner) {
                std::copy(corners[corner].lnK.begin(), corners[corner].lnK.end(),
                          cell.lnK.begin() + corner * numComponents);
            }
        }
        if (store.trials && cell.phase != Phase::Unused) {
            keepTrials(cell, corners);
        }
        const Cell* stored = nullptr;
        {
            std::unique_lock<std::shared_mutex> lock(store.mutex);
            stored = &store.cells.emplace(key, std::move(cell)).first->second;
        }
        ts.cells.emplace(key, stored);
        return *stored;
    }

    //! The multilinear interpolant of ln K in an all-two-phase cell.
    void interpolate(const Cell& cell, const Location& location,
                     std::array<Scalar, numComponents>& lnK) const
    {
        const auto weight = weights(location);
        lnK.fill(0.0);
        for (int corner = 0; corner < numCorners; ++corner) {
            const Scalar* v = cell.lnK.data() + corner * numComponents;
            for (int c = 0; c < numComponents; ++c) {
                lnK[c] += weight[corner] * v[c];
            }
        }
    }

    /*!
     * \brief As the simplex part of evaluate(), when boundary cells are kept:
     *        the d + 1 vertices of the simplex, a boundary when two-phase and
     *        single-phase vertices all have a split.
     */
    template <class VertexFlash, class NegativeFlash, class Useful>
    Phase evaluateSimplexWithBoundary(const Location& location, const VertexFlash& flash,
                                      const NegativeFlash& negativeFlash, const Useful& useful,
                                      std::array<Scalar, numComponents>& lnK, Starts* starts)
    {
        ThreadState& ts = threadState();
        std::array<int, numAxes> order;
        for (int a = 0; a < numAxes; ++a) {
            order[a] = a;
        }
        std::sort(order.begin(), order.end(), [&location](int a, int b) {
            return location.fraction[a] > location.fraction[b];
        });
        std::array<Vertex*, numAxes + 1> vertices{};
        std::array<std::array<int, numAxes>, numAxes + 1> indices{};
        std::array<Scalar, numAxes + 1> weights{};
        bool present = true;
        ts.building = true;
        std::array<int, numAxes> index = location.index;
        for (int k = 0; k <= numAxes; ++k) {
            if (k > 0) {
                ++index[order[k - 1]];
            }
            weights[k] = k == 0 ? 1.0 - location.fraction[order[0]]
                : (k == numAxes ? location.fraction[order[k - 1]]
                                : location.fraction[order[k - 1]] - location.fraction[order[k]]);
            indices[k] = index;
            vertices[k] = &threadVertex(index, flash, &present);
        }
        // Along the walk, vertex k and j differ in |k - j| coordinates.
        const auto distance = [](int a, int b) { return a > b ? a - b : b - a; };
        Phase phase = classify(vertices, indices, distance, negativeFlash);
        ts.building = false;
        ts.counters.hits += present;
        if (starts != nullptr && ts.store->trials) {
            std::array<const Vertex*, numAxes + 1> corners;
            for (int k = 0; k <= numAxes; ++k) {
                corners[k] = vertices[k];
            }
            vertexStarts(corners, weights, *starts);
            if (ts.store->shadowEpsilon > 0.0) {
                bool remote = true;
                for (int k = 0; k <= numAxes; ++k) {
                    remote = remote && corners[k]->tested && corners[k]->phase == corners[0]->phase
                        && (corners[0]->phase == Phase::Liquid || corners[0]->phase == Phase::Vapour)
                        && !corners[k]->trials.stationary[0] && !corners[k]->trials.stationary[1];
                }
                starts->clearlyStable = false;
                for (int k = 0; k <= numAxes && remote && !starts->clearlyStable; ++k) {
                    starts->clearlyStable = relativeChange(*ts.store, indices[k], location)
                        < ts.store->shadowEpsilon * corners[k]->criticalDistance;
                }
            }
        }
        if (phase != Phase::Boundary && phase != Phase::Mixed && phase != Phase::Failed
            && !useful(phase)) {
            return Phase::Unused;
        }
        if (phase == Phase::TwoPhase || phase == Phase::Boundary) {
            lnK.fill(0.0);
            for (int k = 0; k <= numAxes; ++k) {
                for (int c = 0; c < numComponents; ++c) {
                    lnK[c] += weights[k] * vertices[k]->lnK[c];
                }
            }
        }
        return phase;
    }

    /*!
     * \brief Counts what a query led to; the first outcome of a query also
     *        counts for its box, which is given up when none of its first
     *        giveUpQueries queries was answered without the flash.
     */
    void note(Outcome outcome)
    {
        ThreadState& ts = threadState();
        ++ts.counters.outcomes[static_cast<int>(outcome)];
        ts.last.outcome = outcome;
        if (!ts.current) {
            return;
        }
        ++ts.current->queries;
        ts.current->answered += outcome == Outcome::TwoPhaseStart || outcome == Outcome::SinglePhase
            || outcome == Outcome::BoundarySplit || outcome == Outcome::BoundarySingle
            || outcome == Outcome::MarginSingle || outcome == Outcome::Seeded;
        ts.current->givenUp = ts.current->answered == 0 && ts.current->queries >= ts.store->giveUp;
        ts.current = nullptr;
    }

    //! Records the phase state and starts of the calling thread's query, for tools.
    void remember(Phase phase, const Starts& starts)
    {
        ThreadState& ts = threadState();
        ts.last.phase = phase;
        ts.last.starts = starts;
    }

    //! How many of the calling thread's queries led to an outcome.
    long count(Outcome outcome) const
    {
        const ThreadState& ts = threadStateOf();
        return ts.owner == this ? ts.counters.outcomes[static_cast<int>(outcome)] : 0;
    }

    std::size_t vertices() const
    {
        std::lock_guard<std::mutex> lock(storesMutex_);
        std::size_t n = 0;
        for (const auto& s : stores_) {
            std::shared_lock<std::shared_mutex> storeLock(s->mutex);
            n += s->vertices.size();
        }
        return n;
    }

    std::size_t cells() const
    {
        std::lock_guard<std::mutex> lock(storesMutex_);
        std::size_t n = 0;
        for (const auto& s : stores_) {
            std::shared_lock<std::shared_mutex> storeLock(s->mutex);
            n += s->cells.size();
        }
        return n;
    }

    //! Table sizes and use on stderr, when OPM_FLASH_APPROX_STATS = 1: the
    //! counters of every thread that used the table.
    void report()
    {
        if (!PTFlashApproximations::get().printStatistics) {
            return;
        }
        Counters total;
        int threads = 0;
        {
            std::lock_guard<std::mutex> lock(storesMutex_);
            total = merged_;
            threads = mergedThreads_;
            for (const ThreadState* ts : threads_) {
                total.add(ts->counters);
                ++threads;
            }
        }
        if (total.queries == 0) {
            return;
        }
        std::lock_guard<std::mutex> lock(storesMutex_);
        for (const auto& store : stores_) {
            reportStore(*store, total, threads);
        }
    }

private:
    static constexpr int keyBits = std::min(16, 64 / numAxes);
    static constexpr Scalar keyOffset = Scalar(1 << (keyBits - 1));

    static std::uint64_t mix64(std::uint64_t x)
    {
        x ^= x >> 30;
        x *= 0xbf58476d1ce4e5b9ull;
        x ^= x >> 27;
        x *= 0x94d049bb133111ebull;
        x ^= x >> 31;
        return x;
    }

    struct KeyHash
    {
        std::size_t operator()(std::uint64_t key) const
        {
            return static_cast<std::size_t>(mix64(key));
        }
    };

    //! The lattice, vertices and cells of one fluid.
    struct Store
    {
        std::uint64_t fingerprint = 0;
        int dependent = 0;
        int intervals = 0;
        bool simplex = false;
        bool negative = false;
        //! Whether vertices keep their stability trials (Seed, Margin).
        bool trials = false;
        //! A trial starts only where it reached a stationary point at every
        //! vertex (PTFlashApproximations::startOnlyWhereAll).
        bool startOnlyWhereAll = true;
        Scalar shadowEpsilon = 0.0;
        std::uint32_t giveUp = 0;
        Scalar tpdMargin = 0.0;
        Scalar spreadFactor = 0.0;
        Scalar criticalMargin = 0.0;
        std::array<Scalar, numAxes> origin{};
        std::array<Scalar, numAxes> step{};
        mutable std::shared_mutex mutex;
        std::unordered_map<std::uint64_t, Vertex, KeyHash> vertices;
        std::unordered_map<std::uint64_t, Cell, KeyHash> cells;
    };

    /*!
     * \brief What a thread keeps of the table: caches of the cells and
     *        vertices it read, the give-up bookkeeping of the boxes it asked,
     *        its counters. Registered with the table while it uses it, so
     *        that the report counts every thread.
     */
    struct ThreadState
    {
        PTFlashTable* owner = nullptr;
        std::uint64_t generation = 0;
        Store* store = nullptr;
        std::unordered_map<std::uint64_t, const Cell*, KeyHash> cells;
        std::unordered_map<std::uint64_t, Vertex, KeyHash> vertices;
        std::unordered_map<std::uint64_t, Usage, KeyHash> usage;
        //! The box of the query being answered, until note() counts it.
        Usage* current = nullptr;
        bool building = false;
        Counters counters;
        LastQuery last;

        void clearCaches()
        {
            cells.clear();
            vertices.clear();
            usage.clear();
            current = nullptr;
        }

        void leave()
        {
            if (owner != nullptr) {
                owner->deregister(this);
                owner = nullptr;
            }
            clearCaches();
            store = nullptr;
            counters = Counters{};
        }

        ~ThreadState()
        {
            leave();
        }
    };

    static const Starts*& externalStarts_()
    {
        static thread_local const Starts* starts = nullptr;
        return starts;
    }

    static ThreadState& threadStateOf()
    {
        static thread_local ThreadState state;
        return state;
    }

    //! The calling thread's state for this table, reset when it last used
    //! another table or this one before a reset().
    ThreadState& threadState()
    {
        ThreadState& ts = threadStateOf();
        if (ts.owner != this) {
            ts.leave();
            std::lock_guard<std::mutex> lock(storesMutex_);
            threads_.push_back(&ts);
            ts.owner = this;
            ts.generation = generation_.load(std::memory_order_acquire);
        }
        else if (ts.generation != generation_.load(std::memory_order_acquire)) {
            ts.clearCaches();
            ts.store = nullptr;
            ts.generation = generation_.load(std::memory_order_acquire);
        }
        return ts;
    }

    void deregister(ThreadState* ts)
    {
        std::lock_guard<std::mutex> lock(storesMutex_);
        const auto found = std::find(threads_.begin(), threads_.end(), ts);
        if (found != threads_.end()) {
            threads_.erase(found);
            merged_.add(ts->counters);
            ++mergedThreads_;
        }
    }

    //! The table of the process. Never destroyed, as threads may still hold
    //! their caches of it at exit; it reports at exit, after the main
    //! thread's state has been merged.
    static PTFlashTable& sharedTable()
    {
        static PTFlashTable* table = [] {
            auto* t = new PTFlashTable();
            std::atexit([] { sharedTable().report(); });
            return t;
        }();
        return *table;
    }

    template <class Composition>
    static void initialize(Store& store, std::uint64_t fingerprint, const Composition& z)
    {
        const auto& s = PTFlashApproximations::get();
        store.fingerprint = fingerprint;
        store.intervals = s.intervals;
        store.negative = s.negativeFlash;
        store.trials = s.table == PTFlashTableMode::Seed || s.table == PTFlashTableMode::Margin;
        store.startOnlyWhereAll = s.startOnlyWhereAll;
        store.shadowEpsilon = s.shadowEpsilon;
        store.giveUp = static_cast<std::uint32_t>(std::max(0, s.giveUpQueries));
        store.tpdMargin = s.tpdMargin;
        store.spreadFactor = s.spreadFactor;
        store.criticalMargin = s.criticalMargin;
        using Interpolation = PTFlashApproximations::Interpolation;
        store.simplex = s.interpolation == Interpolation::Simplex
            || (s.interpolation == Interpolation::Automatic && numAxes >= 5);
        store.origin[0] = std::log(s.pressureMin);
        store.step[0] = (std::log(s.pressureMax) - store.origin[0]) / s.intervals;
        store.origin[1] = 1.0 / s.temperatureMax;
        store.step[1] = (1.0 / s.temperatureMin - store.origin[1]) / s.intervals;
        store.dependent = 0;
        for (int c = 1; c < numComponents; ++c) {
            if (z[c] > z[store.dependent]) {
                store.dependent = c;
            }
        }
        for (int a = 2; a < numAxes; ++a) {
            store.origin[a] = 0.0;
            store.step[a] = 1.0 / s.intervals;
        }
    }

    static std::uint64_t pack(const std::array<int, numAxes>& index)
    {
        std::uint64_t key = 0;
        for (int a = 0; a < numAxes; ++a) {
            const auto shifted = static_cast<std::uint64_t>(index[a] + (1 << (keyBits - 1)));
            key = (key << keyBits) | (shifted & ((std::uint64_t(1) << keyBits) - 1));
        }
        return key;
    }

    //! The multilinear weights of the corners of a cell at a location.
    static std::array<Scalar, numCorners> weights(const Location& location)
    {
        std::array<Scalar, numCorners> weight;
        weight[0] = 1.0;
        for (int a = 0, size = 1; a < numAxes; ++a, size *= 2) {
            const Scalar t = location.fraction[a];
            for (int corner = 0; corner < size; ++corner) {
                weight[corner + size] = weight[corner] * t;
                weight[corner] *= 1.0 - t;
            }
        }
        return weight;
    }

    /*!
     * \brief The state of a lattice point; false for a point outside the
     *        simplex. A mole fraction on the lower face is a trace, so that
     *        its K is defined.
     */
    static bool point(const Store& store, const std::array<int, numAxes>& index, Scalar& p,
                      Scalar& T, std::array<Scalar, numComponents>& z)
    {
        constexpr Scalar trace = 1e-6;
        Scalar sum = 0.0;
        for (int c = 0, a = 2; c < numComponents; ++c) {
            if (c != store.dependent) {
                z[c] = std::max(store.origin[a] + index[a] * store.step[a], trace);
                sum += z[c];
                ++a;
            }
        }
        const Scalar zDependent = 1.0 - sum;
        if (!(zDependent > -1e-12)) {
            return false;
        }
        z[store.dependent] = std::max(zDependent, trace);
        sum += z[store.dependent];
        for (auto& zc : z) {
            zc /= sum;
        }
        p = std::exp(store.origin[0] + index[0] * store.step[0]);
        T = 1.0 / (store.origin[1] + index[1] * store.step[1]);
        return true;
    }

    /*!
     * \brief A copy of the vertex at a lattice point, flashed and stored on
     *        first use. The flash runs without a lock; where another thread
     *        stored the vertex meanwhile, its copy is kept.
     */
    template <class VertexFlash>
    Vertex sharedVertex(const std::array<int, numAxes>& index, const VertexFlash& flash,
                        bool* present = nullptr)
    {
        ThreadState& ts = threadState();
        Store& store = *ts.store;
        const std::uint64_t key = pack(index);
        {
            std::shared_lock<std::shared_mutex> lock(store.mutex);
            const auto found = store.vertices.find(key);
            if (found != store.vertices.end()) {
                return found->second;
            }
        }
        if (present) {
            *present = false;
        }
        Vertex v;
        Scalar p = 0.0;
        Scalar T = 0.0;
        std::array<Scalar, numComponents> z{};
        if (point(store, index, p, T, z)) {
            ++ts.counters.vertexFlashes;
            v = flash(p, T, z);
            if (v.phase == Phase::TwoPhase) {
                v.negative = Split::Yes;
            }
        }
        std::unique_lock<std::shared_mutex> lock(store.mutex);
        return store.vertices.emplace(key, v).first->second;
    }

    //! The calling thread's copy of a vertex (simplex queries read it at
    //! every query).
    template <class VertexFlash>
    Vertex& threadVertex(const std::array<int, numAxes>& index, const VertexFlash& flash,
                         bool* present = nullptr)
    {
        ThreadState& ts = threadState();
        const std::uint64_t key = pack(index);
        const auto found = ts.vertices.find(key);
        if (found != ts.vertices.end()) {
            return found->second;
        }
        return ts.vertices.emplace(key, sharedVertex(index, flash, present)).first->second;
    }

    /*!
     * \brief The phase state of the vertices of a cell or simplex, with the
     *        negative flashes a boundary needs.
     *
     * The vertices are copies; a negative flash found is also stored with
     * the shared vertex, where another thread may have stored one first.
     *
     * \param distance the number of coordinates in which two vertices differ;
     *        a negative flash starts from ln K of the nearest two-phase vertex.
     */
    template <std::size_t size, class Distance, class NegativeFlash>
    Phase classify(const std::array<Vertex*, size>& vertices,
                   const std::array<std::array<int, numAxes>, size>& indices,
                   const Distance& distance, const NegativeFlash& negativeFlash)
    {
        ThreadState& ts = threadState();
        Store& store = *ts.store;
        bool same = true;
        bool twoPhase = false;
        for (std::size_t k = 0; k < size; ++k) {
            if (vertices[k]->phase == Phase::Failed) {
                return Phase::Failed;
            }
            same = same && vertices[k]->phase == vertices[0]->phase;
            twoPhase = twoPhase || vertices[k]->phase == Phase::TwoPhase;
        }
        if (same) {
            return vertices[0]->phase;
        }
        if (!twoPhase) {
            return Phase::Mixed;
        }
        for (std::size_t k = 0; k < size; ++k) {
            Vertex& v = *vertices[k];
            if (v.negative == Split::Unknown) {
                const std::uint64_t key = pack(indices[k]);
                {
                    std::shared_lock<std::shared_mutex> lock(store.mutex);
                    const Vertex& stored = store.vertices.at(key);
                    if (stored.negative != Split::Unknown) {
                        v.negative = stored.negative;
                        v.L = stored.L;
                        v.lnK = stored.lnK;
                    }
                }
            }
            if (v.negative == Split::Unknown) {
                std::size_t nearest = size;
                for (std::size_t j = 0; j < size; ++j) {
                    if (vertices[j]->phase == Phase::TwoPhase
                        && (nearest == size
                            || distance(static_cast<int>(j), static_cast<int>(k))
                                < distance(static_cast<int>(nearest), static_cast<int>(k)))) {
                        nearest = j;
                    }
                }
                Scalar p = 0.0;
                Scalar T = 0.0;
                std::array<Scalar, numComponents> z{};
                point(store, indices[k], p, T, z);
                ++ts.counters.negativeFlashes;
                Scalar L = v.L;
                std::array<Scalar, numComponents> lnK = v.lnK;
                const Split split = negativeFlash(p, T, z, vertices[nearest]->lnK, L, lnK)
                    ? Split::Yes : Split::No;
                std::unique_lock<std::shared_mutex> lock(store.mutex);
                Vertex& stored = store.vertices.at(pack(indices[k]));
                if (stored.negative == Split::Unknown) {
                    stored.negative = split;
                    if (split == Split::Yes) {
                        stored.L = L;
                        stored.lnK = lnK;
                    }
                }
                v.negative = stored.negative;
                v.L = stored.L;
                v.lnK = stored.lnK;
            }
            if (v.negative != Split::Yes) {
                return Phase::Mixed;
            }
        }
        return Phase::Boundary;
    }

    /*!
     * \brief Whether one vertex's trial t ended clear of the feed as the
     *        margin asks, given the spread of the trial's distance over the
     *        vertices; see Starts::clearlyStable.
     */
    template <std::size_t size>
    static void clearOfInstability(const Store& store,
                                   const std::array<const Vertex*, size>& vertices,
                                   bool& clearlyStable, Scalar& distance,
                                   Scalar& criticalDistance)
    {
        clearlyStable = true;
        distance = std::numeric_limits<Scalar>::infinity();
        criticalDistance = std::numeric_limits<Scalar>::infinity();
        const Phase label = vertices[0]->phase;
        bool collapsed = false;
        for (std::size_t k = 0; k < size; ++k) {
            const Vertex& v = *vertices[k];
            if (!v.tested || v.phase != label
                || (label != Phase::Liquid && label != Phase::Vapour)) {
                clearlyStable = false;
            }
            criticalDistance = std::min(criticalDistance, v.criticalDistance);
        }
        for (int t = 0; t < 2; ++t) {
            std::size_t stationary = 0;
            Scalar lowest = std::numeric_limits<Scalar>::infinity();
            Scalar highest = -std::numeric_limits<Scalar>::infinity();
            for (std::size_t k = 0; k < size; ++k) {
                const Vertex& v = *vertices[k];
                if (v.tested && v.trials.stationary[t]) {
                    ++stationary;
                    lowest = std::min(lowest, v.trials.distance[t]);
                    highest = std::max(highest, v.trials.distance[t]);
                }
            }
            distance = std::min(distance, lowest);
            if (stationary == 0) {
                collapsed = true;
            }
            else if (stationary < size || !std::isfinite(lowest) || !std::isfinite(highest)
                     || !(lowest >= store.tpdMargin)
                     || !(lowest >= store.spreadFactor * (highest - lowest))) {
                clearlyStable = false;
            }
        }
        if (collapsed && !(criticalDistance >= store.criticalMargin)) {
            clearlyStable = false;
        }
    }

    /*!
     * \brief The largest relative change from a lattice point to a state,
     *        in p, T and every mole fraction (the shadow-region rule).
     */
    static Scalar relativeChange(const Store& store, const std::array<int, numAxes>& index,
                                 const Location& location)
    {
        constexpr Scalar trace = 1e-6;
        const auto at = [&store](int a, Scalar position) {
            return store.origin[a] + position * store.step[a];
        };
        Scalar change = std::abs(std::exp(at(0, location.index[0] + location.fraction[0])
                                          - at(0, index[0])) - 1.0);
        change = std::max(change, std::abs(at(1, index[1])
                                           / at(1, location.index[1] + location.fraction[1]) - 1.0));
        Scalar stateRest = 1.0;
        Scalar vertexRest = 1.0;
        for (int a = 2; a < numAxes; ++a) {
            const Scalar zs = at(a, location.index[a] + location.fraction[a]);
            const Scalar zv = std::max(at(a, index[a]), trace);
            stateRest -= zs;
            vertexRest -= zv;
            change = std::max(change, std::abs(zs - zv) / zv);
        }
        vertexRest = std::max(vertexRest, trace);
        change = std::max(change, std::abs(stateRest - vertexRest) / vertexRest);
        return change;
    }

    //! The trials of the single-phase corners of a cell, and whether it is
    //! clearly stable.
    void keepTrials(Cell& cell, const std::array<Vertex, numCorners>& corners) const
    {
        const Store& store = *threadStateOf().store;
        bool any = false;
        for (const Vertex& v : corners) {
            any = any || (v.tested && (v.trials.stationary[0] || v.trials.stationary[1]));
        }
        if (any) {
            cell.trialFlags.assign(numCorners, 0);
            cell.trialLnK.assign(numCorners * 2 * numComponents, 0.0);
            for (int corner = 0; corner < numCorners; ++corner) {
                const Vertex& v = corners[corner];
                for (int t = 0; t < 2; ++t) {
                    if (v.tested && v.trials.stationary[t]) {
                        cell.trialFlags[corner] |= static_cast<std::uint8_t>(1 << t);
                        std::copy(v.trials.lnK[t].begin(), v.trials.lnK[t].end(),
                                  cell.trialLnK.begin() + (2 * corner + t) * numComponents);
                    }
                }
            }
        }
        if (cell.phase == Phase::Liquid || cell.phase == Phase::Vapour) {
            std::array<const Vertex*, numCorners> pointers;
            for (int corner = 0; corner < numCorners; ++corner) {
                pointers[corner] = &corners[corner];
            }
            clearOfInstability(store, pointers, cell.clearlyStable, cell.distance,
                               cell.criticalDistance);
            if (store.shadowEpsilon > 0.0) {
                cell.remote = true;
                cell.critical.resize(numCorners);
                for (int corner = 0; corner < numCorners; ++corner) {
                    const Vertex& v = corners[corner];
                    cell.remote = cell.remote && v.tested && v.phase == cell.phase
                        && !v.trials.stationary[0] && !v.trials.stationary[1];
                    cell.critical[corner] = v.criticalDistance;
                }
            }
        }
    }

    /*!
     * \brief The starts of a state in a cell: each trial from the weighted
     *        mean of ln K over the corners where it reached a stationary
     *        point, weights renormalised; else, in a two-phase or boundary
     *        cell, both from the interpolated split.
     */
    void cellStarts(const Cell& cell, const Location& location, Starts& starts) const
    {
        const Store& store = *threadStateOf().store;
        starts.clearlyStable = cell.clearlyStable;
        if (store.shadowEpsilon > 0.0) {
            starts.clearlyStable = false;
            if (cell.remote) {
                for (int corner = 0; corner < numCorners && !starts.clearlyStable; ++corner) {
                    std::array<int, numAxes> index = location.index;
                    for (int a = 0; a < numAxes; ++a) {
                        index[a] += (corner >> a) & 1;
                    }
                    starts.clearlyStable = relativeChange(store, index, location)
                        < store.shadowEpsilon * cell.critical[corner];
                }
            }
        }
        starts.distance = cell.distance;
        starts.criticalDistance = cell.criticalDistance;
        const auto weight = weights(location);
        const bool all = threadStateOf().store->startOnlyWhereAll;
        if (!cell.trialFlags.empty()) {
            for (int t = 0; t < 2; ++t) {
                Scalar total = 0.0;
                int stationary = 0;
                starts.lnK[t].fill(0.0);
                for (int corner = 0; corner < numCorners; ++corner) {
                    if (cell.trialFlags[corner] & (1 << t)) {
                        ++stationary;
                        total += weight[corner];
                        const Scalar* v = cell.trialLnK.data() + (2 * corner + t) * numComponents;
                        for (int c = 0; c < numComponents; ++c) {
                            starts.lnK[t][c] += weight[corner] * v[c];
                        }
                    }
                }
                if (total > 0.0 && (!all || stationary == numCorners)) {
                    for (auto& lnK : starts.lnK[t]) {
                        lnK /= total;
                    }
                    starts.trial[t] = true;
                }
            }
        }
        if ((cell.phase == Phase::TwoPhase || cell.phase == Phase::Boundary)
            && !(starts.trial[0] && starts.trial[1])) {
            std::array<Scalar, numComponents> lnK;
            interpolate(cell, location, lnK);
            for (int t = 0; t < 2; ++t) {
                if (!starts.trial[t]) {
                    starts.lnK[t] = lnK;
                    starts.trial[t] = true;
                }
            }
        }
    }

    //! As cellStarts(), over the vertices of a simplex.
    template <std::size_t size>
    void vertexStarts(const std::array<const Vertex*, size>& vertices,
                      const std::array<Scalar, size>& weight, Starts& starts) const
    {
        const Store& store = *threadStateOf().store;
        clearOfInstability(store, vertices, starts.clearlyStable, starts.distance,
                           starts.criticalDistance);
        bool allSplit = true;
        std::array<Scalar, numComponents> splitLnK{};
        for (std::size_t k = 0; k < size; ++k) {
            allSplit = allSplit && vertices[k]->hasSplit();
            for (int c = 0; c < numComponents; ++c) {
                splitLnK[c] += weight[k] * vertices[k]->lnK[c];
            }
        }
        for (int t = 0; t < 2; ++t) {
            Scalar total = 0.0;
            std::size_t stationary = 0;
            starts.lnK[t].fill(0.0);
            for (std::size_t k = 0; k < size; ++k) {
                const Vertex& v = *vertices[k];
                if (v.tested && v.trials.stationary[t]) {
                    ++stationary;
                    total += weight[k];
                    for (int c = 0; c < numComponents; ++c) {
                        starts.lnK[t][c] += weight[k] * v.trials.lnK[t][c];
                    }
                }
            }
            if (total > 0.0 && (!store.startOnlyWhereAll || stationary == size)) {
                for (auto& lnK : starts.lnK[t]) {
                    lnK /= total;
                }
                starts.trial[t] = true;
            }
            else if (allSplit) {
                starts.lnK[t] = splitLnK;
                starts.trial[t] = true;
            }
        }
    }

    void reportStore(const Store& store, const Counters& total, int threads) const
    {
        std::shared_lock<std::shared_mutex> storeLock(store.mutex);
        std::size_t phases[7] = {0, 0, 0, 0, 0, 0, 0};
        std::size_t cellBytes = 0;
        std::size_t clear = 0;
        for (const auto& [key, c] : store.cells) {
            ++phases[static_cast<int>(c.phase)];
            clear += c.clearlyStable;
            cellBytes += sizeof(Cell) + sizeof(key) + 2 * sizeof(void*)
                + (c.lnK.size() + c.trialLnK.size()) * sizeof(Scalar) + c.trialFlags.size();
        }
        std::size_t failedVertices = 0;
        std::size_t tested = 0;
        for (const auto& [key, v] : store.vertices) {
            failedVertices += v.phase == Phase::Failed;
            tested += v.tested;
        }
        const std::size_t vertexBytes
            = store.vertices.size() * (sizeof(Vertex) + sizeof(std::uint64_t) + 2 * sizeof(void*));
        std::cerr << "OBL-TABLE components " << numComponents
                  << " intervals " << store.intervals
                  << (store.simplex ? " simplex" : " multilinear")
                  << " queries " << total.queries << " present " << total.hits << " vertex-flashes "
                  << total.vertexFlashes << " vertices " << store.vertices.size() << " (failed "
                  << failedVertices << ") cells " << store.cells.size() << " (two-phase " << phases[1]
                  << ", liquid " << phases[2] << ", vapour " << phases[3] << ", mixed " << phases[4]
                  << ", unused " << phases[5] << ", failed " << phases[0] << ", boundary " << phases[6]
                  << ") negative-flashes " << total.negativeFlashes
                  << " bytes " << vertexBytes + cellBytes << " threads " << threads
                  << (PTFlashApproximations::get().shared ? " shared" : " per-thread") << std::endl;
        if (store.trials) {
            std::cerr << "OBL-MARGIN tested-vertices " << tested << " clearly-stable-cells " << clear
                      << " tpd " << store.tpdMargin << " spread " << store.spreadFactor
                      << " critical " << store.criticalMargin << std::endl;
        }
        if (store.giveUp > 0) {
            std::cerr << "OBL-GIVEUP after " << store.giveUp << " queries-not-asked "
                      << total.givenUpQueries << std::endl;
        }
        if (std::accumulate(total.outcomes.begin(), total.outcomes.end(), 0L) > 0) {
            static constexpr const char* names[] = {"two-phase-start", "two-phase-retry",
                "single-phase", "boundary-split", "boundary-retry", "boundary-single",
                "boundary-band", "flash", "margin-single", "seeded"};
            std::cerr << "OBL-OUTCOMES";
            for (int o = 0; o < static_cast<int>(Outcome::Count); ++o) {
                std::cerr << ' ' << names[o] << ' ' << total.outcomes[o];
            }
            std::cerr << std::endl;
        }
    }

    mutable std::mutex storesMutex_;
    std::vector<std::unique_ptr<Store>> stores_;
    std::atomic<std::uint64_t> generation_{0};
    std::vector<ThreadState*> threads_;
    Counters merged_;
    int mergedThreads_ = 0;
};

} // namespace Opm

#endif // OPM_PTFLASH_TABLE_HPP
