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
 * \brief Isenthalpic (pressure-enthalpy, "P-H") flash: given the pressure and
 *        overall composition carried by a fluid state and a specified molar
 *        enthalpy, find the temperature at which the flashed mixture has that
 *        enthalpy, and leave the state flashed at the solution.
 *
 * The isothermal flash (PTFlash) is reused unmodified. The search solves
 * r(T) = H(T) - hSpec, with the mixture enthalpy H of MixtureEnthalpy
 * (caloric or eos_departure model) or of a replacement provider, in up to
 * three stages. Each falls back to the next stage if it does not converge or
 * if a flash at its solution misses the enthalpy tolerance:
 *
 *   1. With the built-in eos_departure model, a phase split carried by the
 *      incoming state and the temperature are solved for together by
 *      Newton's method, without an isothermal flash. A state that carries
 *      no split starts from its overall composition as one phase; an
 *      isothermal flash at that solution runs the stability test, and a
 *      split it finds starts the iteration again.
 *   2. A safeguarded Newton iteration on T from the incoming temperature.
 *   3. A bracket search, refined by false position.
 *
 * A feed of one component in its two-phase region is answered at its
 * saturation temperature, and a nearly pure feed there is started from that
 * saturation state (see PHFlash::solve()). sensitivities() gives dT and dL
 * with respect to (h, p, z) of an answer.
 *
 * See PHFlash::solve() for the stages and their derivatives.
 *
 * Contract notes:
 * - The specified enthalpy is molar [J/mol] and has to be computed on the
 *   datum of MixtureEnthalpy (the ideal gas at
 *   ComponentCp::referenceTemperature()) with the same model. A datum or model
 *   mismatch shows as a systematically wrong temperature, not as a failure.
 * - The temperature search stays inside the fit range of every cp polynomial
 *   in the table (ComponentCp::minTemperature, maxTemperature).
 * - The fluid state's value type has to be a DenseAd::Evaluation, as
 *   PTFlash::solve requires; plain-double states do not compile. Values only:
 *   after solve() the derivatives of the state are those of the final
 *   isothermal flash at the solution temperature, held fixed (none for the
 *   saturation branch). The sensitivity of the solution temperature
 *   (dT/d{H,p,z}) is not propagated; PHFlash::sensitivities() computes it.
 * - With the caloric model the mixture enthalpy does not depend on the phase
 *   split (H = sum_i z_i h_i(T)) and increases strictly with T, so the root
 *   is unique. With the built-in provider this H is evaluated without a flash
 *   during the search, and the state is flashed once, at the solution.
 * - With the eos_departure model H(T) has slope kinks at bubble and dew
 *   crossings, which the search converges across. Taking a single-phase
 *   residual on the stable cubic root (MixtureEnthalpy) removes the jumps
 *   that switching the single-phase label alone would cause. A pure fluid at
 *   saturation keeps a real jump: an enthalpy between the liquid and vapour
 *   values there has a physical two-phase solution, whose vapour fraction the
 *   enthalpy fixes. A search over temperature alone cannot represent it;
 *   with PHFlashConfig::pureComponent the saturation branch solves it, and
 *   without it solve() reports failure there.
 * - Where the isothermal flash or the enthalpy cannot be evaluated (see the
 *   note on solve()), that temperature is skipped and the search goes on past
 *   it, both while it looks for a bracket and on a bracket. A root inside a
 *   temperature range that cannot be evaluated is not found, nor is one that
 *   the search does not reach within its limits on evaluations and iterations.
 */
#ifndef OPM_PH_FLASH_HPP
#define OPM_PH_FLASH_HPP

#include <opm/material/components/ComponentCp.hpp>
#include <opm/material/constraintsolvers/MixtureEnthalpy.hpp>
#include <opm/material/constraintsolvers/PTFlash.hpp>
#include <opm/material/constraintsolvers/PTFlashMethod.hpp>
#include <opm/material/densead/Evaluation.hpp>
#include <opm/material/fluidstates/CompositionalFluidState.hpp>

#include <opm/common/OpmLog/OpmLog.hpp>

#include <dune/common/fmatrix.hh>
#include <dune/common/fvector.hh>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numeric>
#include <optional>
#include <stdexcept>
#include <type_traits>
#include <vector>

#include <fmt/format.h>

namespace Opm {

/*!
 * \brief Run configuration of the isenthalpic flash: the enthalpy model and
 *        the temperature search.
 *
 * The search interval is [tempMin, tempMax] intersected with the fit range of
 * every cp polynomial in cpTable. A specified enthalpy outside the range that
 * the evaluable part of the interval attains makes solve() return false.
 *
 * Defaults: the caloric model is the one whose inversion is well posed for
 * every feed (H(T) is strictly increasing and needs no phase split). It
 * omits the latent heat and the pressure dependence of the enthalpy (no
 * Joule-Thomson effect); use eos_departure where those matter. 270-460 K
 * (about -3 to 187 C) covers reservoir and near-wellbore conditions and lies
 * inside the fit range of the cp polynomials of the components shipped with
 * OPM. Both are starting values; set them for the problem at hand.
 */
template <class Scalar, int numComponents>
struct PHFlashConfig {
    //! Per-component ideal-gas heat-capacity polynomials, indexed like the
    //! fluid system's components. Has to be populated by the caller: solve()
    //! returns false for the default-constructed, all-zero table.
    CpTable<Scalar, numComponents> cpTable{};
    //! Search interval [K], further limited to the fit range of cpTable.
    Scalar tempMin = 270.0;
    Scalar tempMax = 460.0;
    //! Temperature tolerance [K]: the bracket search has converged when the
    //! bracket is at most this wide, and a Newton iteration when its step in
    //! T is. Also the resolution to which the boundary of a temperature range
    //! that cannot be evaluated is located, and the distance within which a
    //! root at that boundary is accepted.
    Scalar temperatureTolerance = 1e-6;
    //! Acceptance tolerance on the enthalpy residual |H(T) - hSpec| [J/mol],
    //! checked at the converged temperature. Where the enthalpy jumps, the
    //! bracket converges onto the jump although there is no root; this check
    //! reports that case as a failure.
    Scalar enthalpyTolerance = 1.0;
    //! Iteration limit of each Newton iteration on T and of the bracket
    //! search. A Newton stage that reaches it hands over to the next stage,
    //! and the bracket search fails. The combined Newton iteration of stage 1
    //! has a limit of its own.
    int maxIterations = 100;
    EnthalpyModel model = EnthalpyModel::caloric;
    //! Run the Newton stages of PHFlash::solve() from the incoming
    //! temperature and phase split before the bracket search. Off by default:
    //! the bracket search alone reads only the pressure and the overall
    //! composition of the incoming state.
    bool newtonStart = true;
    //! Run the combined Newton stage (stage 1 of PHFlash::solve()). Off,
    //! the Newton stage on T alone precedes the bracket search.
    bool combinedNewton = true;
    //! Start the combined Newton stage also from a state that carries
    //! neither a phase split nor a single-phase label (L outside [0, 1], as
    //! for a cold start of the isothermal flash): from the overall
    //! composition as one phase, as for a single-phase label.
    bool coldStart = true;
    //! Form the Jacobian of the combined Newton stage from the analytic
    //! composition derivatives of the fluid system's fugacity coefficients
    //! (where it gives them) and temperature-seeded evaluations, instead of
    //! by AD in all its unknowns. The equations are the same.
    bool analyticSplit = true;
    //! Evaluate the enthalpy of one phase and its temperature derivative in
    //! the Newton iteration on one phase from temperature-seeded
    //! evaluations (three updates of a phase instead of six); the same
    //! residual.
    bool seededOnePhase = true;
    //! Solve a feed of one component (every other mole fraction zero) at
    //! its saturation temperature where the specified enthalpy lies between
    //! those of its saturated liquid and vapour: there the enthalpy fixes the
    //! vapour fraction and not the temperature, which a search over the
    //! temperature cannot represent.
    bool pureComponent = true;
};

/*!
 * \brief The isenthalpic (P-H) flash: solves H(p, T, z) = hSpec for the
 *        temperature by a bracketed search over the isothermal flash,
 *        optionally preceded by Newton's method from the incoming state,
 *        with the mixture-enthalpy model selected in the configuration.
 *
 * EnthalpyCalc provides the enthalpy. A replacement needs a static
 * mixtureEnthalpy(fluidState, cpTable, eosRegionIdx, model) returning the molar
 * enthalpy [J/mol] of a flashed state, as MixtureEnthalpy does. A replacement
 * is evaluated on the caller's state flashed at a trial temperature, and gets
 * the bracket search alone, whatever cfg.newtonStart, unless it declares
 * static constexpr bool newtonStage = true. It then also takes part in the
 * Newton stage on T, which evaluates it on a fluid-state type of its own and,
 * for the slope, on copies of such a state moved slightly along the tangent
 * of the phase split (see slopeAlongFlash()), where L can lie slightly
 * outside [0, 1] and the mole fractions of a phase need not sum to one.
 */
template <class Scalar, class FluidSystem,
          class EnthalpyCalc = MixtureEnthalpy<Scalar, FluidSystem>>
struct PHFlash {
    static constexpr int numComponents = FluidSystem::numComponents;

    using Config = PHFlashConfig<Scalar, numComponents>;

    /*!
     * \brief Solve H(p, T, z) = hSpec for T and flash the state at the
     *        solution.
     *
     * The stages run in this order. A stage's solution is accepted once the
     * state flashed there meets cfg.enthalpyTolerance. Each stage falls back
     * to the next if it does not converge or if its solution is not accepted.
     *
     *   0. With cfg.pureComponent and the built-in eos_departure model, a
     *      feed of one component whose enthalpy lies between those of its
     *      saturated liquid and vapour is answered at its saturation
     *      temperature with the lever rule (saturationStart()); a feed of at
     *      least 1 - nearPureFeed of one component there, without a split
     *      carried in, runs the combined Newton iteration of stage 1 from
     *      that saturation state, verified as in stage 1.
     *   1. With cfg.newtonStart, cfg.combinedNewton and the built-in
     *      eos_departure model, Newton's method from the incoming phase split
     *      (fromIncomingSplit()): on the split and T together for two phases
     *      (splitNewton()), on T with the enthalpy of the phase for one,
     *      without an isothermal flash. With cfg.coldStart a state without a
     *      split or label starts as one phase. The two-phase Jacobian is
     *      analytic where the fluid system gives the composition derivatives
     *      of its fugacity coefficients (cfg.analyticSplit, assembleSplit()),
     *      else by AD with the temperature derivative of the residual
     *      enthalpy as a central difference
     *      (MixtureEnthalpy::departurePhaseEnthalpy). A solution is accepted
     *      where the flash there meets the enthalpy tolerance and finds the
     *      phase state the stage solved for; otherwise the stage runs again
     *      from the state that flash left, up to maxSplitAttempts times.
     *   2. With cfg.newtonStart and the built-in provider, or a replacement
     *      that declares newtonStage, a safeguarded Newton iteration on T
     *      from the incoming temperature (newton()), one isothermal flash per
     *      iterate (none with the built-in caloric model, see below). dH/dT
     *      is a central difference of H along the tangent of the phase split,
     *      which the flash carries by AD (slopeAlongFlash()).
     *   3. False position (illinois()) on the bracket that stage 2 found, or
     *      else on one searched for over the interval (findBracket()).
     *
     * With the caloric model of the built-in provider, H does not depend on
     * the split: stages 2 and 3 then evaluate it without a flash, and dH/dT
     * is the heat capacity.
     *
     * \param[in,out] fluidState in: the pressure, the overall mole
     *        fractions, and, with cfg.newtonStart, the temperature where
     *        stages 1 and 2 start (moved to the nearer end of the search
     *        interval if outside it, and replaced by its midpoint if not
     *        finite). For stage 1, the liquid fraction and phase compositions
     *        as PTFlash leaves them, only as a starting point. A two-phase
     *        state with a zero mole fraction in either phase skips the stage,
     *        as does a single-phase state whose two phases do not hold one
     *        composition summing to one.
     *        Out, on success: the solution temperature, and the
     *        liquid fraction and phase compositions of the state flashed
     *        there. On failure the state is left at the last trial and is not
     *        valid.
     * \param hSpec specified molar mixture enthalpy [J/mol]
     * \param cfg the enthalpy model and the temperature search
     * \param twoPhaseMethod iteration scheme of the isothermal flash
     * \param ptTolerance convergence tolerance of the isothermal flash
     * \param eosRegionIdx reservoir EOS region of the isothermal flash and of
     *        the eos_departure enthalpy
     * \param verbosity verbosity of the isothermal flash; at 1 or more a
     *        solution from the incoming phase split, a Newton stage that
     *        hands over to the next stage, and a bracket found next to a
     *        temperature that cannot be evaluated, are logged
     * \return true when a stage converged and the residual |H(T) - hSpec| of
     *         the state flashed at its solution is within
     *         cfg.enthalpyTolerance.
     *         false for an all-zero cp table, a search interval that is empty
     *         after limiting it to the cp fit range, a failed search, a failed
     *         flash at the solution, or a final residual above the tolerance.
     *
     * \note A std::runtime_error or a Dune::FMatrixError from the isothermal
     *       flash or the enthalpy, and a residual that is not finite, are
     *       treated as "cannot evaluate here"; std::logic_error propagates.
     */
    template <class FluidState>
    static bool solve(FluidState& fluidState,
                      const Scalar hSpec,
                      const Config& cfg,
                      const PTFlashMethod twoPhaseMethod,
                      const Scalar ptTolerance,
                      const unsigned eosRegionIdx,
                      const int verbosity = 0)
    {
        // An all-zero table makes H(T) identically zero, which would let
        // hSpec = 0 "succeed" at an arbitrary end of the interval.
        Scalar cpMagnitude = 0.0;
        for (const auto& cp : cfg.cpTable) {
            cpMagnitude += std::abs(cp.c0) + std::abs(cp.c1)
                         + std::abs(cp.c2) + std::abs(cp.c3);
        }
        if (!(cpMagnitude > 0.0)) {
            return false;
        }

        // Search only where every cp polynomial is inside its fit range.
        Scalar tLo = cfg.tempMin;
        Scalar tHi = cfg.tempMax;
        for (const auto& cp : cfg.cpTable) {
            tLo = std::max(tLo, cp.minTemperature);
            tHi = std::min(tHi, cp.maxTemperature);
        }
        if (!(tLo < tHi)) {
            return false;
        }

        // Newton's method starts from the incoming temperature; the bracket
        // search alone does not read it.
        const Scalar incoming = cfg.newtonStart ? getValue(fluidState.temperature(0))
                                                : std::numeric_limits<Scalar>::quiet_NaN();
        const Scalar start = std::isfinite(incoming) ? std::clamp(incoming, tLo, tHi)
                                                     : Scalar(0.5) * (tLo + tHi);

        WarmStart warmStart(std::min(Scalar(0.1) * (tHi - tLo), Scalar(15.0)));
        // The ratios of an incoming two-phase state seed the first flashes
        // of the Newton stages, K only.
        if (cfg.newtonStart) {
            warmStart.storeIncoming(fluidState, start);
        }

        auto residualAt = [&](const Scalar T) {
            using ValueType = typename FluidState::ValueType;
            return flashedResidual(fluidState, ValueType(T), hSpec, cfg, warmStart,
                                   twoPhaseMethod, ptTolerance, eosRegionIdx, verbosity);
        };

        // With the caloric model of the built-in provider, H = sum_i z_i h_i(T)
        // does not depend on the phase split, and the search needs no flash.
        // Its slope is sum_i z_i cp_i(T).
        const bool searchWithoutFlash = builtInProvider && cfg.model == EnthalpyModel::caloric;

        auto caloricTrial = [&](const Scalar T) -> std::optional<SlopedTrial> {
            Scalar h = 0.0;
            Scalar cp = 0.0;
            for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
                const Scalar z = getValue(fluidState.moleFraction(compIdx));
                h += z * cfg.cpTable[compIdx].enthalpyIntegral(T);
                cp += z * cfg.cpTable[compIdx].heatCapacity(T);
            }
            const Scalar r = h - hSpec;
            if (!std::isfinite(r)) {
                return std::nullopt;
            }
            return SlopedTrial{Trial{T, r}, std::isfinite(cp) ? std::optional<Scalar>(cp)
                                                              : std::nullopt};
        };

        // The trials of the bracket search need values only: with the
        // built-in provider they flash a value-only copy of the state, without
        // the derivative pass of PTFlash::solve. The state itself is flashed
        // at the solution.
        ScalarState trialState;
        for (const auto phaseIdx : {FluidSystem::oilPhaseIdx, FluidSystem::gasPhaseIdx}) {
            trialState.setPressure(phaseIdx, getValue(fluidState.pressure(phaseIdx)));
        }
        for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
            trialState.setMoleFraction(compIdx, getValue(fluidState.moleFraction(compIdx)));
        }

        // r = H(T) - hSpec; empty where it cannot be evaluated at T or is not
        // finite.
        auto evaluate = [&](const Scalar T) -> std::optional<Scalar> {
            if (!searchWithoutFlash) {
                if constexpr (builtInProvider) {
                    return flashedResidual(trialState, T, hSpec, cfg, warmStart, twoPhaseMethod,
                                           ptTolerance, eosRegionIdx, verbosity);
                }
                else {
                    return residualAt(T);
                }
            }
            if (const auto trial = caloricTrial(T)) {
                return trial->trial.residual;
            }
            return std::nullopt;
        };

        // Flash the state at the solution, and accept it only if the
        // enthalpy matches there.
        auto withinTolerance = [&](const std::optional<Scalar>& residual) {
            return residual && std::abs(*residual) <= cfg.enthalpyTolerance;
        };
        auto acceptAt = [&](const Scalar T) { return withinTolerance(residualAt(T)); };
        // The flash at the solution of the Newton stage on T takes the split
        // of the trial it converged on, when that trial ran its stability
        // test and lies within confirmedSplitWindow (see WarmStart).
        auto acceptNewtonSolution = [&](const Scalar T) {
            using ValueType = typename FluidState::ValueType;
            return withinTolerance(flashedResidual(fluidState, ValueType(T), hSpec, cfg,
                                                   warmStart, twoPhaseMethod, ptTolerance,
                                                   eosRegionIdx, verbosity,
                                                   SplitReuse::tested));
        };

        // A feed of one component inside its two-phase region: the
        // saturation temperature and the vapour fraction the enthalpy gives.
        // A feed that is nearly one component, with an enthalpy inside that
        // component's two-phase region and no split carried in: the combined
        // Newton stage from the saturation state of that component, verified
        // as stage 1 (a narrow-boiling feed, whose two-phase band a search
        // over T can step over).
        if constexpr (builtInProvider) {
            if (cfg.pureComponent && cfg.model == EnthalpyModel::eos_departure) {
                const auto saturated = saturationStart(fluidState, hSpec, tLo, tHi, cfg,
                                                       eosRegionIdx);
                if (saturated && saturated->pure
                    && setPureSplit(fluidState, *saturated, eosRegionIdx)) {
                    if (verbosity >= 1) {
                        OpmLog::debug(fmt::format("PHFlash: one component at its saturation "
                                                  "temperature {} K",
                                                  saturated->saturation.temperature));
                    }
                    return true;
                }
                const Scalar incomingL = getValue(fluidState.L());
                const bool carriesSplit = incomingL > 0.0 && incomingL < 1.0;
                if (saturated && !carriesSplit && cfg.newtonStart && cfg.combinedNewton) {
                    const auto split = splitNewton(fluidState, saturated->x, saturated->y,
                                                   saturated->liquidFraction,
                                                   saturated->saturation.temperature, hSpec,
                                                   tLo, tHi, cfg, ptTolerance, eosRegionIdx);
                    if (split && split->liquidFraction > 0.0 && split->liquidFraction < 1.0) {
                        warmStart.storeSplit(split->ratios, split->liquidFraction,
                                             split->temperature);
                        using ValueType = typename FluidState::ValueType;
                        const auto residual
                            = flashedResidual(fluidState, ValueType(split->temperature), hSpec,
                                              cfg, warmStart, twoPhaseMethod, ptTolerance,
                                              eosRegionIdx, verbosity, SplitReuse::tested);
                        const Scalar flashedL = getValue(fluidState.L());
                        if (withinTolerance(residual) && flashedL > 0.0 && flashedL < 1.0) {
                            if (verbosity >= 1) {
                                OpmLog::debug(fmt::format("PHFlash: solved from the saturation "
                                                          "state of the main component at {} K",
                                                          split->temperature));
                            }
                            return true;
                        }
                    }
                }
            }
        }

        // Stage 1: a phase split carried by the incoming state is solved for
        // together with the temperature, without an isothermal flash; one
        // flash at the solution verifies it. A two-phase solution passes its
        // split on to that flash (see WarmStart). Where that flash does not
        // confirm it, the stage runs once more, from the state that flash left.
        if constexpr (builtInProvider) {
            if (cfg.newtonStart && cfg.combinedNewton
                && cfg.model == EnthalpyModel::eos_departure) {
                Scalar from = start;
                for (int attempt = 0; attempt < maxSplitAttempts; ++attempt) {
                    const auto solution = fromIncomingSplit(fluidState, from, hSpec, tLo, tHi,
                                                            cfg, ptTolerance, eosRegionIdx,
                                                            verbosity);
                    if (!solution) {
                        break;
                    }
                    const Scalar temperature = solution->temperature;
                    const bool twoPhase = solution->liquidFraction > 0.0
                                          && solution->liquidFraction < 1.0;
                    if (twoPhase) {
                        warmStart.storeSplit(solution->ratios, solution->liquidFraction,
                                             temperature);
                    }
                    using ValueType = typename FluidState::ValueType;
                    const auto residual = twoPhase
                        ? flashedResidual(fluidState, ValueType(temperature), hSpec, cfg,
                                          warmStart, twoPhaseMethod, ptTolerance, eosRegionIdx,
                                          verbosity, SplitReuse::tested)
                        : residualAt(temperature);
                    // The flash has to find the phase state the stage solved
                    // for: a single-phase solution next to a phase boundary
                    // can meet the enthalpy tolerance on a split the flash
                    // finds there, whose own root lies elsewhere.
                    const Scalar flashedL = getValue(fluidState.L());
                    const bool confirmed = withinTolerance(residual)
                        && (flashedL > 0.0 && flashedL < 1.0) == twoPhase;
                    if (confirmed) {
                        if (verbosity >= 1) {
                            OpmLog::debug(fmt::format("PHFlash: solved from the incoming phase "
                                                      "split at {} K",
                                                      temperature));
                        }
                        return true;
                    }
                    if (verbosity >= 1) {
                        OpmLog::debug(fmt::format("PHFlash: the flash at {} K does not confirm "
                                                  "the solution from the incoming phase split",
                                                  temperature));
                    }
                    if (!residual) {
                        break;
                    }
                    from = temperature;
                }
            }
        }

        // Stage 2: Newton's method on T; its bracket, if any, seeds stage 3.
        std::optional<Bracket> bracket;
        if constexpr (newtonStageProvider) {
            if (cfg.newtonStart) {
                // The stage flashes a copy of the state whose temperature is
                // its one AD variable: the isothermal flash then carries
                // dL/dT, dx/dT and dy/dT, which give the slope of r without a
                // further flash.
                SearchState searchState;
                searchState.setPressure(FluidSystem::oilPhaseIdx,
                                        getValue(fluidState.pressure(FluidSystem::oilPhaseIdx)));
                searchState.setPressure(FluidSystem::gasPhaseIdx,
                                        getValue(fluidState.pressure(FluidSystem::gasPhaseIdx)));
                for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
                    searchState.setMoleFraction(compIdx,
                                                getValue(fluidState.moleFraction(compIdx)));
                }

                // r and dr/dT; empty where r cannot be evaluated at T.
                // reuseSplit passes a nearby split on with its L (see
                // WarmStart).
                auto evaluateWithSlope = [&](const Scalar T,
                                             const bool reuseSplit) -> std::optional<SlopedTrial> {
                    if (searchWithoutFlash) {
                        return caloricTrial(T);
                    }
                    const auto r = flashedResidual(searchState, SearchEval::createVariable(T, 0),
                                                   hSpec, cfg, warmStart, twoPhaseMethod,
                                                   ptTolerance, eosRegionIdx, verbosity,
                                                   reuseSplit ? SplitReuse::nearby
                                                              : SplitReuse::none);
                    if (!r) {
                        return std::nullopt;
                    }
                    return SlopedTrial{Trial{T, *r},
                                       slopeAlongFlash(searchState, tLo, tHi, cfg, eosRegionIdx),
                                       warmStart.lastFlashTested()};
                };

                const auto outcome = newton(evaluateWithSlope, start, tLo, tHi, cfg);
                if (outcome.temperature && acceptNewtonSolution(*outcome.temperature)) {
                    return true;
                }
                bracket = outcome.bracket;
                if (verbosity >= 1) {
                    const auto stop = outcome.temperature
                                          ? "is not confirmed by the flash at its solution"
                                          : "did not converge";
                    OpmLog::debug(fmt::format("PHFlash: the Newton stage from {} K {}; the "
                                              "bracket search goes on {}",
                                              start, stop,
                                              bracket ? "from its bracket" : "over the interval"));
                }
            }
        }

        // Stage 3: false position on a bracket.
        if (!bracket) {
            bracket = findBracket(evaluate, tLo, tHi, cfg, verbosity);
            if (!bracket) {
                return false;
            }
        }
        const auto temperature = illinois(evaluate, *bracket, cfg, verbosity);
        if (!temperature) {
            return false;
        }
        return acceptAt(*temperature);
    }

    /*!
     * \brief Sensitivities of a P-H answer to its specification: the
     *        derivatives of the temperature T and the liquid fraction L with
     *        respect to the molar enthalpy h, the pressure p and the overall
     *        mole fractions z, at fixed values of the others.
     *
     * The composition derivatives are taken along e_i - e_{n-1}: z_i grows
     * and the last mole fraction gives way, as in a simulator whose last
     * mole fraction is one minus the others (index n-1 holds 0).
     */
    struct Sensitivities
    {
        Scalar dTdh = 0.0; //!< [K mol/J]
        Scalar dTdp = 0.0; //!< [K/Pa]
        std::array<Scalar, numComponents> dTdz{};
        Scalar dLdh = 0.0; //!< [mol/J]
        Scalar dLdp = 0.0; //!< [1/Pa]
        std::array<Scalar, numComponents> dLdz{};
    };

    /*!
     * \brief Sensitivities of the answer that solve() left in fluidState,
     *        under the eos_departure model of the built-in provider, by the
     *        implicit function theorem on the equations the answer solves.
     *
     * - Two phases: the equations of the combined Newton stage (component
     *   balances, equal fugacities, closure, H = L h_L + (1 - L) h_V = h) in
     *   (x, y, L, T); ds/dtheta = -J^{-1} dF/dtheta with the Jacobian J of
     *   assembleSplit() at the answer. Its enthalpy row takes d h/d w_j as
     *   the partial molar enthalpy, which is exact along directions that
     *   keep the phase sums, as every direction here does.
     * - One phase: H(T) = h of z on its stable root, so dT/dh = 1/c_p,
     *   dT/dp = -(dH/dp)/c_p, dT/dz = -(dH/dz)/c_p; L does not move.
     * - One component in two phases: T is the saturation temperature, which
     *   h does not move: dT/dh = 0, dL/dh = 1/(h_L - h_V), dT/dp the
     *   Clapeyron slope of the cubic, dL/dp from the enthalpy balance along
     *   the saturation line. The composition derivatives are not defined
     *   there (a trace of a second component opens a two-phase band) and are
     *   left NaN.
     *
     * Both phase pressures move with p. The pressure derivatives of the
     * enthalpies are central differences over 1e-6 p.
     *
     * \return nothing where the fluid system gives no analytic composition
     *         derivatives of the fugacity coefficients, for another model, or
     *         where an evaluation fails or J is singular
     */
    template <class FluidState>
    static std::optional<Sensitivities> sensitivities(const FluidState& fluidState,
                                                      const Config& cfg,
                                                      const unsigned eosRegionIdx)
    {
        if constexpr (!analyticFugacityDerivatives) {
            return std::nullopt;
        }
        else {
            if (cfg.model != EnthalpyModel::eos_departure) {
                return std::nullopt;
            }
            try {
                return sensitivities_(fluidState, cfg, eosRegionIdx);
            }
            catch (const std::runtime_error&) {
                return std::nullopt;
            }
            catch (const Dune::FMatrixError&) {
                return std::nullopt;
            }
        }
    }

private:
    //! A temperature [K] and its residual r = H(T) - hSpec [J/mol].
    struct Trial
    {
        Scalar temperature;
        Scalar residual;
    };

    //! Two evaluated temperatures lo.temperature <= hi.temperature whose
    //! residuals have opposite signs, or that hold a zero residual.
    struct Bracket
    {
        Trial lo;
        Trial hi;
    };

    //! Limit on the evaluations of one bracketToward() call.
    static constexpr int maxBoundarySteps = 64;

    //! A trial with the slope dr/dT [J/(mol K)], where that can be evaluated.
    struct SlopedTrial
    {
        Trial trial;
        std::optional<Scalar> slope;
        //! Whether the flash of the trial ran its stability test.
        bool stabilityTested = true;
    };

    //! Where the Newton stage stopped: the converged temperature, if it
    //! converged, and the bracket it found, if any.
    struct NewtonOutcome
    {
        std::optional<Scalar> temperature;
        std::optional<Bracket> bracket;
    };

    //! A converged split of the combined Newton stage: its temperature, its
    //! liquid fraction, which lies outside (0, 1) where the mixture is a
    //! single phase at that temperature (a negative flash), and its
    //! equilibrium ratios y/x. A single-phase solution of stage 1 has
    //! liquidFraction -1 and no ratios.
    struct SplitSolution
    {
        Scalar temperature;
        Scalar liquidFraction;
        std::array<Scalar, numComponents> ratios{};
    };

    //! Limit on one Newton step [K]. A poor slope, at a kink of H(T) or far
    //! from the root, cannot throw a trial across the interval. The Newton
    //! stage on T doubles it after each step cut to it until the root is
    //! bracketed.
    static constexpr Scalar maxNewtonStep = 30.0;

    //! Distance [K] within which a Newton trial takes a converged two-phase
    //! split on with its L (see WarmStart).
    static constexpr Scalar splitWindow = 5.0;

    //! A Newton trial reached by a step [K] longer than this takes the split
    //! on. A shorter step usually precedes convergence; that trial runs the
    //! stability test (rule 1).
    static constexpr Scalar splitReuseStep = 0.1;

    //! Distance [K] within which the flash at the solution of the Newton
    //! stage on T takes the split of a trial that ran its stability test.
    static constexpr Scalar confirmedSplitWindow = 1e-3;

    //! Which cached split a flash takes on with its L (see WarmStart).
    enum class SplitReuse
    {
        none,   //!< K only (rule 1)
        nearby, //!< a split within splitWindow
        tested  //!< a split within confirmedSplitWindow whose flash ran its stability test
    };

    //! Distance [K] from T of the two states whose enthalpies give dr/dT:
    //! small against the curvature of H(T), large against its round-off. An
    //! error in the slope changes the Newton step, not the solution, which
    //! the residual decides.
    static constexpr Scalar slopeStep = 1e-3;

    //! The value-only state the trials of the bracket search are flashed on.
    using ScalarState = CompositionalFluidState<Scalar, FluidSystem>;

    //! The isothermal flash: on a value-only state without the derivative
    //! pass, on any other with it.
    template <class FluidState>
    static void flash(FluidState& fluidState,
                      const PTFlashMethod twoPhaseMethod,
                      const Scalar ptTolerance,
                      const unsigned eosRegionIdx,
                      const int verbosity)
    {
        using Flash = PTFlash<Scalar, FluidSystem, true>;
        if constexpr (std::is_same_v<typename FluidState::ValueType, Scalar>) {
            Flash::flash_solve_scalar(fluidState, twoPhaseMethod, ptTolerance, eosRegionIdx,
                                      verbosity);
        }
        else {
            Flash::solve(fluidState, twoPhaseMethod, ptTolerance, eosRegionIdx, verbosity);
        }
    }

    //! The state of the Newton stage: temperature is the one AD variable.
    using SearchEval = DenseAd::Evaluation<Scalar, 1>;
    using SearchState = CompositionalFluidState<SearchEval, FluidSystem>;

    static constexpr bool builtInProvider =
        std::is_same_v<EnthalpyCalc, MixtureEnthalpy<Scalar, FluidSystem>>;

    //! Whether the Newton stage on T, which evaluates the provider on
    //! SearchState, runs with this provider. A replacement opts in, since a
    //! check of the call alone does not see into the body of a template.
    static constexpr bool newtonStageProvider =
        builtInProvider || requires { requires EnthalpyCalc::newtonStage; };

    //! The state of the combined Newton stage, with AD variables x (slots
    //! 0 to n-1), y (n to 2n-1), L (2n) and T (2n+1).
    static constexpr int numSplitUnknowns = 2 * numComponents + 2;
    using SplitEval = DenseAd::Evaluation<Scalar, numSplitUnknowns>;
    using SplitState = CompositionalFluidState<SplitEval, FluidSystem>;

    //! Limit on the iterations of the combined Newton stage. From a nearby
    //! split it converges in a few; one that needs more hands over.
    static constexpr int maxSplitIterations = 20;

    //! Limit on the runs of the combined Newton stage, each from the state
    //! the flash at the solution of the run before left. From a cold start:
    //! one phase, then the split the flash found there, then one phase
    //! again where that split ends outside the two-phase region.
    static constexpr int maxSplitAttempts = 3;

    //! A combined Newton step damped below this fraction has stalled.
    static constexpr Scalar stalledStep = 1e-8;

    //! Below this sum_i ln(y_i/x_i)^2 the two phases count as one, as in
    //! PTFlash.
    static constexpr Scalar coincidentPhases = 1e-5;

    /*!
     * \brief Warm start between nearby trials: the equilibrium ratios of a
     *        converged two-phase trial seed the next isothermal flash better
     *        than the Wilson estimate.
     *
     * Two rules keep this sound:
     *
     *   1. Only K is reused; L is always reset to -1. PTFlash runs its
     *      stability test only when L is outside (0, 1), and the test starts
     *      from the incoming K. A reused interior L would skip the stability
     *      test, and near a phase boundary a stale split can converge to the
     *      trivial root x = y = z without throwing. Every split is therefore
     *      checked for stability at its own (T, p, z).
     *
     *   2. The seed is reused only within maxStep of the temperature that
     *      produced it. With rule 1 this is a performance choice, not a
     *      correctness guard. The two ends of the interval are evaluated back
     *      to back, too far apart to seed each other.
     *
     * The Newton stage on T relaxes rule 1: a trial within splitWindow of a
     * converged two-phase trial, reached by a step longer than
     * splitReuseStep, takes its L too and skips the stability test. The
     * flash goes on to the negative flash, which labels a mixture that has
     * left the two-phase region as one phase, and PTFlash retests the
     * stability of a split that collapses onto coincident phases. The
     * Newton stage converges only on a trial that ran its stability test,
     * and the flash at its solution, within confirmedSplitWindow of that
     * trial, takes the trial's split on: the trial verified the phase state,
     * and the negative flash labels a mixture that left the two-phase region
     * in between. The flash that verifies a two-phase solution of the
     * combined Newton stage takes that split on in the same way: the
     * stage solved the flash equations there, from the split of a flashed
     * state, so the flash checks its enthalpy, not its phase state.
     *
     * Only a two-phase split with strictly positive x and y is cached
     * (single-phase ratios carry no information, and a zero mole fraction
     * would cache K = 0). The cached ratios are y/x of the converged state;
     * fluidState.K() is an input of the flash, not a result.
     */
    struct WarmStart
    {
        explicit WarmStart(const Scalar window)
            : maxStep(window)
        {}

        //! Seed a flash at T from the cached ratios; false if they do not
        //! apply. A converged split that reuse admits also passes its L, so
        //! that the flash skips its stability test.
        template <class FluidState>
        bool seed(FluidState& fluidState, const Scalar T,
                  const SplitReuse reuse = SplitReuse::none)
        {
            using ValueType = typename FluidState::ValueType;

            passedSplit = false;
            if (!(valid && std::abs(T - temperature) <= maxStep)) {
                return false;
            }
            for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
                fluidState.setKvalue(compIdx, ValueType(K[compIdx]));
            }
            const bool reuseSplit = splitReusable
                && ((reuse == SplitReuse::nearby && std::abs(T - temperature) <= splitWindow)
                    || (reuse == SplitReuse::tested && splitTested
                        && std::abs(T - temperature) <= confirmedSplitWindow));
            if (reuseSplit) {
                OPM_FLASH_COUNT(cacheHits);
                fluidState.setLvalue(ValueType(liquidFraction));
                passedSplit = true;
            }
            else {
                fluidState.setLvalue(ValueType(-1.0)); // rule 1
            }
            return true;
        }

        //! Whether the last seed passed a split on with its L.
        bool passedSplitOn() const
        {
            return passedSplit;
        }

        //! Whether the last stored flash ran its stability test.
        bool lastFlashTested() const
        {
            return lastTested;
        }

        //! Cache the equilibrium ratios that a two-phase incoming state
        //! carries (L in (0, 1), every K positive and finite) for a flash at
        //! T. As the converged ratios of a trial, they seed K only (rule 1).
        template <class FluidState>
        void storeIncoming(const FluidState& fluidState, const Scalar T)
        {
            const Scalar L = getValue(fluidState.L());
            valid = L > 0.0 && L < 1.0;
            for (int compIdx = 0; valid && compIdx < numComponents; ++compIdx) {
                K[compIdx] = getValue(fluidState.K(compIdx));
                valid = K[compIdx] > 0.0 && std::isfinite(K[compIdx]);
            }
            temperature = T;
            splitReusable = false;
        }

        //! Cache the converged split of a state flashed at T, if it
        //! qualifies; tested tells whether the flash ran its stability test.
        template <class FluidState>
        void store(const FluidState& fluidState, const Scalar T, const bool tested = true)
        {
            lastTested = tested;
            const Scalar L = getValue(fluidState.L());
            valid = L > 0.0 && L < 1.0;
            if (!valid) {
                return;
            }
            temperature = T;
            liquidFraction = L;
            splitReusable = true;
            splitTested = tested;
            for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
                const Scalar x = getValue(
                    fluidState.moleFraction(FluidSystem::oilPhaseIdx, compIdx));
                const Scalar y = getValue(
                    fluidState.moleFraction(FluidSystem::gasPhaseIdx, compIdx));
                if (!(x > 0.0) || !(y > 0.0)) {
                    valid = false;
                    return;
                }
                K[compIdx] = y / x;
            }
        }

        //! Cache the split (K, L) that the combined Newton stage solved for
        //! at T, for the flash that verifies it there; it counts as tested
        //! (rule 1 is relaxed as for a trial that ran its stability test).
        void storeSplit(const std::array<Scalar, numComponents>& ratios, const Scalar L,
                        const Scalar T)
        {
            valid = std::ranges::all_of(ratios, [](const Scalar k) {
                return k > 0.0 && std::isfinite(k);
            });
            temperature = T;
            liquidFraction = L;
            splitReusable = valid;
            splitTested = valid;
            K = ratios;
        }

        void drop()
        {
            valid = false;
        }

    private:
        Scalar maxStep;
        bool valid = false;
        std::array<Scalar, numComponents> K{};
        Scalar temperature = 0.0;
        Scalar liquidFraction = -1.0;
        bool splitReusable = false;
        bool splitTested = false;
        bool passedSplit = false;
        bool lastTested = true;
    };

    /*!
     * \brief Flash the state at T and return r = H(T) - hSpec of the flashed
     *        state.
     *
     * A warm-started flash that fails drops the seed and retries cold. The
     * derivatives that temperature carries are propagated by the flash.
     * reuse selects the cached split passed on with its L (see WarmStart).
     *
     * \return r(T), or nothing where the isothermal flash or the enthalpy
     *         throws std::runtime_error or Dune::FMatrixError, or where r is
     *         not finite
     */
    template <class FluidState>
    static std::optional<Scalar> flashedResidual(FluidState& fluidState,
                                                 const typename FluidState::ValueType& temperature,
                                                 const Scalar hSpec,
                                                 const Config& cfg,
                                                 WarmStart& warmStart,
                                                 const PTFlashMethod twoPhaseMethod,
                                                 const Scalar ptTolerance,
                                                 const unsigned eosRegionIdx,
                                                 const int verbosity,
                                                 const SplitReuse reuse = SplitReuse::none)
    {
        using ValueType = typename FluidState::ValueType;

        OPM_FLASH_COUNT(phEvaluations);
        const Scalar T = getValue(temperature);
        fluidState.setTemperature(temperature);

        bool solved = false;
        bool tested = true;
        if (warmStart.seed(fluidState, T, reuse)) {
            tested = !warmStart.passedSplitOn();
            try {
                flash(fluidState, twoPhaseMethod, ptTolerance, eosRegionIdx, verbosity);
                solved = true;
            }
            catch (const std::runtime_error&) {
                warmStart.drop();
            }
            catch (const Dune::FMatrixError&) {
                warmStart.drop();
            }
        }

        try {
            if (!solved) {
                for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
                    fluidState.setKvalue(compIdx, fluidState.wilsonK_(compIdx, eosRegionIdx));
                }
                fluidState.setLvalue(ValueType(-1.0));
                flash(fluidState, twoPhaseMethod, ptTolerance, eosRegionIdx, verbosity);
                tested = true;
            }
            warmStart.store(fluidState, T, tested);

            const Scalar r = getValue(EnthalpyCalc::mixtureEnthalpy(
                fluidState, cfg.cpTable, eosRegionIdx, cfg.model)) - hSpec;
            if (std::isfinite(r)) {
                return r;
            }
        }
        catch (const std::runtime_error&) {
        }
        catch (const Dune::FMatrixError&) {
        }
        return std::nullopt;
    }

    /*!
     * \brief dr/dT of a search state flashed at T.
     *
     * The isothermal flash leaves dL/dT, dx/dT and dy/dT in the derivatives of
     * the state. The enthalpy is evaluated on two copies of the state moved
     * along that tangent to slopeStep on either side of T, within [tLo, tHi],
     * and dr/dT is their difference quotient. This needs no further flash,
     * and holds for single-phase states too, whose split does not move. The
     * enthalpy provider returns values only, which rules out AD for dr/dT.
     *
     * \return dr/dT, or nothing where the enthalpy cannot be evaluated on a
     *         copy or the quotient is not finite
     */
    static std::optional<Scalar> slopeAlongFlash(const SearchState& state,
                                                 const Scalar tLo,
                                                 const Scalar tHi,
                                                 const Config& cfg,
                                                 const unsigned eosRegionIdx)
    {
        const Scalar T = state.temperature(0).value();
        const Scalar below = std::max(T - slopeStep, tLo);
        const Scalar above = std::min(T + slopeStep, tHi);
        if (!(above > below)) {
            return std::nullopt;
        }

        auto enthalpyAt = [&](const Scalar t) {
            const Scalar s = t - T;
            SearchState moved = state;
            moved.setTemperature(SearchEval(t));
            for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
                for (const auto phaseIdx : {FluidSystem::oilPhaseIdx, FluidSystem::gasPhaseIdx}) {
                    const auto& x = state.moleFraction(phaseIdx, compIdx);
                    moved.setMoleFraction(phaseIdx, compIdx,
                                          SearchEval(x.value() + s * x.derivative(0)));
                }
            }
            moved.setLvalue(SearchEval(state.L().value() + s * state.L().derivative(0)));
            return getValue(EnthalpyCalc::mixtureEnthalpy(moved, cfg.cpTable, eosRegionIdx, cfg.model));
        };

        try {
            const Scalar slope = (enthalpyAt(above) - enthalpyAt(below)) / (above - below);
            if (!std::isfinite(slope)) {
                return std::nullopt;
            }
            return slope;
        }
        catch (const std::runtime_error&) {
            return std::nullopt;
        }
        catch (const Dune::FMatrixError&) {
            return std::nullopt;
        }
    }

    /*!
     * \brief Safeguarded Newton iteration on r(T) from t in [tLo, tHi].
     *
     * H increases with T, so a trial with r > 0 bounds the root from above
     * and one with r < 0 from below. The Newton step is taken where the slope
     * is positive and the step stays inside these bounds. Otherwise the
     * iteration bisects between the bounds once both are evaluated, and before
     * that moves toward the root by the step limit. No step is longer than
     * the step limit, maxNewtonStep at first; until both bounds are
     * evaluated, a step cut to the limit doubles it for the next step, so a
     * root far from the start is reached in a few trials. The iteration has
     * converged when the Newton step is
     * within cfg.temperatureTolerance, and then returns the temperature after
     * that step, or when the bounds are.
     *
     * It stops without a temperature where a trial cannot be evaluated, where
     * it reaches an end of the interval without a sign change, or after
     * cfg.maxIterations.
     *
     * A trial reached by a step longer than splitReuseStep may take a nearby
     * split on and skip its stability test (see WarmStart); the iteration
     * converges only on a trial that ran it, and evaluates the next point
     * with the test where an untested trial would have converged, and the
     * same point with the test where it would have stopped at an end of the
     * interval.
     *
     * \param evaluate returns r(T) and dr/dT, or nothing where r cannot be
     *        evaluated; its second argument allows the split to be taken on
     * \return the converged temperature, if any, and the bracket of the
     *         evaluated bounds, if both are
     */
    template <class EvaluateWithSlope>
    static NewtonOutcome newton(const EvaluateWithSlope& evaluate,
                                Scalar t,
                                const Scalar tLo,
                                const Scalar tHi,
                                const Config& cfg)
    {
        std::optional<Trial> below; // evaluated, with r < 0
        std::optional<Trial> above; // evaluated, with r > 0
        Scalar lower = tLo;
        Scalar upper = tHi;
        auto bracket = [&]() -> std::optional<Bracket> {
            if (below && above) {
                return Bracket{*below, *above};
            }
            return std::nullopt;
        };

        // A trial reached by a long step takes a nearby split on (see
        // WarmStart); the first takes one from an earlier stage, if any.
        bool reuseSplit = true;
        Scalar stepLimit = maxNewtonStep;
        // |r| of the last two trials: a residual that two Newton steps inside
        // the bracket have not halved sits next to a jump of H(T) (the stable
        // cubic root of one phase switches there), where Newton's steps only
        // creep toward the jump.
        std::array<Scalar, 2> previousResiduals{std::numeric_limits<Scalar>::infinity(),
                                                std::numeric_limits<Scalar>::infinity()};
        for (int iteration = 0; iteration < cfg.maxIterations; ++iteration) {
            const auto sloped = evaluate(t, reuseSplit);
            if (!sloped) {
                return {std::nullopt, bracket()};
            }
            const bool creeping = std::abs(sloped->trial.residual)
                                  > Scalar(0.5) * previousResiduals[1];
            previousResiduals = {std::abs(sloped->trial.residual), previousResiduals[0]};
            const Trial& trial = sloped->trial;
            if (trial.residual == 0.0) {
                return {t, bracket()};
            }
            if (trial.residual > 0.0) {
                above = trial;
                upper = t;
            }
            else {
                below = trial;
                lower = t;
            }

            const bool newtonStep = sloped->slope && *sloped->slope > 0.0;
            const Scalar step = newtonStep ? -trial.residual / *sloped->slope : 0.0;
            const bool stepConverged = newtonStep && std::abs(step) <= cfg.temperatureTolerance;
            if (!sloped->stabilityTested
                && (stepConverged
                    || (below && above && upper - lower <= cfg.temperatureTolerance)))
            {
                // Converge only on a trial that ran its stability test: the
                // residual of a split taken on differs from that of the full
                // flash within the tolerance of the isothermal flash.
                t = stepConverged ? std::clamp(t + step, lower, upper) : t;
                reuseSplit = false;
                continue;
            }
            // The step costs no evaluation and makes the residual at the
            // solution quadratically small rather than of order slope * step.
            if (stepConverged) {
                return {std::clamp(t + step, lower, upper), bracket()};
            }
            if (below && above && upper - lower <= cfg.temperatureTolerance) {
                return {t, bracket()};
            }

            Scalar next = t + step;
            bool limited = false;
            if (!(next > lower && next < upper) || (creeping && below && above)) {
                if (below && above) {
                    next = Scalar(0.5) * (lower + upper);
                }
                else {
                    next = trial.residual > 0.0 ? t - stepLimit : t + stepLimit;
                    limited = true;
                }
            }
            limited = limited || std::abs(next - t) > stepLimit;
            next = std::clamp(next, t - stepLimit, t + stepLimit);
            next = std::clamp(next, lower, upper);
            if (next == t) {
                if (!sloped->stabilityTested) {
                    // The step points past an end of the interval from a
                    // split taken on: its residual differs from that of the
                    // full flash within the tolerance of the isothermal
                    // flash, which decides here.
                    reuseSplit = false;
                    continue;
                }
                return {std::nullopt, bracket()};
            }
            if (limited && !(below && above)) {
                stepLimit *= 2.0;
            }
            reuseSplit = std::abs(next - t) > splitReuseStep;
            t = next;
        }
        return {std::nullopt, bracket()};
    }

    /*!
     * \brief Solution temperature from the phase split of the incoming state,
     *        without an isothermal flash.
     *
     * A two-phase split (0 < L < 1, positive x and y, distinct phases) starts
     * splitNewton() from the temperature start. A two-phase state that
     * carries its equilibrium ratios K and L but not its phase compositions
     * (either phase does not sum to one) starts from x = z / (L + (1 - L) K)
     * and y = K x, each normalised. Where splitNewton() converges to a
     * liquid fraction outside (0, 1), singlePhaseNewton() goes on from its
     * temperature. A single-phase state as PTFlash leaves it (L = 0 or 1,
     * x = y summing to one), or one that carries only that label (x = y = 0),
     * starts singlePhaseNewton().
     *
     * \return the temperature, with the split where it is two-phase, or
     *         nothing for another incoming state or where the iteration does
     *         not converge
     */
    template <class FluidState>
    static std::optional<SplitSolution> fromIncomingSplit(const FluidState& fluidState,
                                                          const Scalar start,
                                                          const Scalar hSpec,
                                                          const Scalar tLo,
                                                          const Scalar tHi,
                                                          const Config& cfg,
                                                          const Scalar ptTolerance,
                                                          const unsigned eosRegionIdx,
                                                          const int verbosity)
    {
        const Scalar L = getValue(fluidState.L());
        std::array<Scalar, numComponents> x{};
        std::array<Scalar, numComponents> y{};
        for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
            x[compIdx] = getValue(fluidState.moleFraction(FluidSystem::oilPhaseIdx, compIdx));
            y[compIdx] = getValue(fluidState.moleFraction(FluidSystem::gasPhaseIdx, compIdx));
        }

        std::optional<Scalar> temperature;
        std::optional<SplitSolution> twoPhase;
        if (cfg.coldStart && !(L >= 0.0 && L <= 1.0)) {
            // A cold start carries no information on the phases: the
            // iteration starts from the overall composition as one phase, as
            // for a single-phase label, and the flash at its solution runs
            // its stability test.
            temperature = singlePhaseNewton(fluidState, start, hSpec, tLo, tHi, cfg, eosRegionIdx);
        }
        else if (L == 0.0 || L == 1.0) {
            // PTFlash leaves both phases of a single-phase state at the
            // overall composition. A state that carries the label alone, with
            // no phase compositions, starts from z as well: the iteration
            // reads only z, and the flash at its solution runs its stability
            // test. Other compositions are not used.
            const Scalar sumX = std::accumulate(x.begin(), x.end(), Scalar(0.0));
            const auto isZero = [](const Scalar w) { return w == 0.0; };
            const bool labelOnly = std::ranges::all_of(x, isZero) && std::ranges::all_of(y, isZero);
            if (x != y || !(std::abs(sumX - 1.0) <= 1e-6 || labelOnly)) {
                return std::nullopt;
            }
            temperature = singlePhaseNewton(fluidState, start, hSpec, tLo, tHi, cfg, eosRegionIdx);
        }
        else {
            const auto sumsToOne = [](const std::array<Scalar, numComponents>& w) {
                return std::abs(std::accumulate(w.begin(), w.end(), Scalar(0.0)) - 1.0) <= 1e-6;
            };
            if (L > 0.0 && L < 1.0 && !(sumsToOne(x) && sumsToOne(y))) {
                splitFromRatios(fluidState, L, x, y);
            }
            const auto inUnitInterval = [](const Scalar w) { return w > 0.0 && w <= 1.0; };
            if (!(L > 0.0 && L < 1.0) || !std::ranges::all_of(x, inUnitInterval)
                || !std::ranges::all_of(y, inUnitInterval) || phasesCoincide(x, y))
            {
                return std::nullopt;
            }
            const auto split = splitNewton(fluidState, x, y, L, start, hSpec, tLo, tHi, cfg,
                                           ptTolerance, eosRegionIdx);
            if (split && split->liquidFraction > 0.0 && split->liquidFraction < 1.0) {
                temperature = split->temperature;
                twoPhase = split;
            }
            else if (split) {
                temperature = singlePhaseNewton(fluidState, split->temperature, hSpec, tLo, tHi,
                                                cfg, eosRegionIdx);
            }
        }
        if (!temperature && verbosity >= 1) {
            OpmLog::debug(fmt::format("PHFlash: the Newton stage on the incoming phase split "
                                      "from {} K did not converge",
                                      start));
        }
        if (twoPhase || !temperature) {
            return twoPhase;
        }
        return SplitSolution{*temperature, -1.0};
    }

    /*!
     * \brief Phase compositions x = z / (L + (1 - L) K) and y = K x of the
     *        equilibrium ratios and the liquid fraction L of the state, each
     *        normalised to sum to one. A ratio that is not positive and finite
     *        leaves both at zero, which skips the combined stage.
     */
    template <class FluidState>
    static void splitFromRatios(const FluidState& fluidState,
                                const Scalar L,
                                std::array<Scalar, numComponents>& x,
                                std::array<Scalar, numComponents>& y)
    {
        x.fill(0.0);
        y.fill(0.0);
        std::array<Scalar, numComponents> xs{};
        std::array<Scalar, numComponents> ys{};
        Scalar sumX = 0.0;
        Scalar sumY = 0.0;
        for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
            const Scalar K = getValue(fluidState.K(compIdx));
            if (!(K > 0.0 && std::isfinite(K))) {
                return;
            }
            xs[compIdx] = getValue(fluidState.moleFraction(compIdx)) / (L + (1.0 - L) * K);
            ys[compIdx] = K * xs[compIdx];
            sumX += xs[compIdx];
            sumY += ys[compIdx];
        }
        if (!(sumX > 0.0 && sumY > 0.0)) {
            return;
        }
        for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
            x[compIdx] = xs[compIdx] / sumX;
            y[compIdx] = ys[compIdx] / sumY;
        }
    }

    /*!
     * \brief newton() on the enthalpy of the overall composition z as one
     *        phase; its slope is dH/dT at fixed composition.
     */
    template <class FluidState>
    static std::optional<Scalar> singlePhaseNewton(const FluidState& fluidState,
                                                   const Scalar start,
                                                   const Scalar hSpec,
                                                   const Scalar tLo,
                                                   const Scalar tHi,
                                                   const Config& cfg,
                                                   const unsigned eosRegionIdx)
    {
        SearchState state;
        state.setPressure(FluidSystem::oilPhaseIdx,
                          getValue(fluidState.pressure(FluidSystem::oilPhaseIdx)));
        state.setPressure(FluidSystem::gasPhaseIdx,
                          getValue(fluidState.pressure(FluidSystem::gasPhaseIdx)));
        for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
            const Scalar z = getValue(fluidState.moleFraction(compIdx));
            state.setMoleFraction(compIdx, z);
            state.setMoleFraction(FluidSystem::oilPhaseIdx, compIdx, z);
            state.setMoleFraction(FluidSystem::gasPhaseIdx, compIdx, z);
        }
        // Either label: MixtureEnthalpy takes one phase of z on its stable root.
        state.setLvalue(1.0);

        // The composition carries no derivatives, so the slope along the
        // (empty) flash tangent is dH/dT at fixed composition.
        auto evaluate = [&](const Scalar T, bool /*reuseSplit*/) -> std::optional<SlopedTrial> {
            OPM_FLASH_COUNT(phSinglePhaseIterations);
            if (cfg.seededOnePhase) {
                return onePhaseTrial(state, T, hSpec, cfg, eosRegionIdx);
            }
            state.setTemperature(SearchEval(T));
            try {
                const Scalar r = getValue(EnthalpyCalc::mixtureEnthalpy(
                    state, cfg.cpTable, eosRegionIdx, cfg.model)) - hSpec;
                if (!std::isfinite(r)) {
                    return std::nullopt;
                }
                return SlopedTrial{Trial{T, r}, slopeAlongFlash(state, tLo, tHi, cfg, eosRegionIdx)};
            }
            catch (const std::runtime_error&) {
                return std::nullopt;
            }
            catch (const Dune::FMatrixError&) {
                return std::nullopt;
            }
        };
        return newton(evaluate, start, tLo, tHi, cfg).temperature;
    }

    //! Whether the compositions x and y are one phase (see coincidentPhases).
    static bool phasesCoincide(const std::array<Scalar, numComponents>& x,
                               const std::array<Scalar, numComponents>& y)
    {
        Scalar measure = 0.0;
        for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
            const Scalar logRatio = std::log(y[compIdx] / x[compIdx]);
            measure += logRatio * logRatio;
        }
        return measure < coincidentPhases;
    }

    //! Whether the fluid system gives the fugacity coefficients of a phase
    //! with the composition derivatives of their logarithms on values, as
    //! PTFlash's analytic Newton uses them.
    static constexpr bool analyticFugacityDerivatives
        = requires(const CompositionalFluidState<Scalar, FluidSystem>& fluidState,
                   const typename FluidSystem::template ParameterCache<Scalar>& paramCache,
                   std::array<Scalar, numComponents>& coefficients,
                   std::array<std::array<Scalar, numComponents>, numComponents>* derivatives) {
              FluidSystem::fugacityCoefficientsAndDerivatives(fluidState, paramCache, 0u,
                                                              coefficients, derivatives);
          };

    //! Temperature step [K] of the one-sided difference of d/dT sum_i w_i
    //! ln(phi_i) that gives the residual heat capacity of a phase where the
    //! fluid system has no exact one (phaseTerms()). It enters the Jacobian
    //! only: the residuals do not depend on it.
    static constexpr Scalar heatCapacityStep = 1e-3;

    //! The state of the temperature-seeded evaluations: temperature is the
    //! one AD variable (as SearchState).
    using SeededState = CompositionalFluidState<SearchEval, FluidSystem>;

    //! A phase of composition w at (p, T): its fugacity coefficients (as the
    //! fluid system gives them), d ln(phi_i)/dw_j and d ln(phi_i)/dT, and its
    //! molar enthalpy h and heat capacity cp at fixed composition under the
    //! eos_departure model, on the cubic root of the phase, with d h / d w_j
    //! and d h / d p.
    struct PhaseTerms
    {
        std::array<Scalar, numComponents> phi{};
        std::array<std::array<Scalar, numComponents>, numComponents> dLnPhi{};
        std::array<Scalar, numComponents> dLnPhiDT{};
        Scalar enthalpy = 0.0;
        Scalar heatCapacity = 0.0;
        //! d h / d w_j at a constant temperature and pressure
        std::array<Scalar, numComponents> enthalpyDw{};
        //! d h / d p at a constant temperature and composition; NaN where
        //! phaseTerms() has no exact one (the caller takes a difference)
        Scalar enthalpyDp = std::numeric_limits<Scalar>::quiet_NaN();
    };

    /*!
     * \brief PhaseTerms of phase phaseIdx with composition w at T and the
     *        phase pressures of fluidState.
     *
     * One update of the phase on values, with the analytic composition
     * derivatives of the fluid system. A fluid system with
     * phaseTemperatureDerivatives() then gives the rest exactly from the same
     * update: d ln(phi_i)/dT, the residual enthalpy -R T^2 dS/dT (S = sum_i
     * w_i ln(phi_i) in MixtureEnthalpy's closed form, so h is the enthalpy
     * mixtureEnthalpy() gives the phase) and the derivatives of dS/dT in T,
     * w_j and p. Otherwise, and where it does not apply: an update with
     * temperature as the one AD variable, for d ln(phi_i)/dT and dS/dT, and
     * once more 1 mK higher (and lower if centralHeatCapacity) for the
     * residual heat capacity; d S / d w_j = ln(phi_j) + ln(Z - B) for the
     * closed form S of the cubic gives d h / d w_j = h_j^ig - R T^2
     * (d ln(phi_j)/dT + d ln(Z - B)/dT).
     */
    template <class FluidState>
    static void phaseTerms(const FluidState& fluidState,
                           const unsigned phaseIdx,
                           const std::array<Scalar, numComponents>& w,
                           const Scalar T,
                           const Config& cfg,
                           const unsigned eosRegionIdx,
                           PhaseTerms& terms,
                           const bool centralHeatCapacity = false)
    {
        using BuiltIn = MixtureEnthalpy<Scalar, FluidSystem>;
        constexpr Scalar R = Constants<Scalar>::R;
        const Scalar pOil = getValue(fluidState.pressure(FluidSystem::oilPhaseIdx));
        const Scalar pGas = getValue(fluidState.pressure(FluidSystem::gasPhaseIdx));

        ScalarState values;
        values.setPressure(FluidSystem::oilPhaseIdx, pOil);
        values.setPressure(FluidSystem::gasPhaseIdx, pGas);
        values.setTemperature(T);
        for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
            values.setMoleFraction(phaseIdx, compIdx, w[compIdx]);
        }
        typename FluidSystem::template ParameterCache<Scalar> valueCache(eosRegionIdx);
        valueCache.updatePhase(values, phaseIdx);
        FluidSystem::fugacityCoefficientsAndDerivatives(values, valueCache, phaseIdx, terms.phi,
                                                        &terms.dLnPhi);

        if constexpr (requires { typename FluidSystem::PhaseTemperatureDerivatives; }) {
            typename FluidSystem::PhaseTemperatureDerivatives exact;
            if (FluidSystem::phaseTemperatureDerivatives(values, valueCache, phaseIdx, exact)) {
                const auto& slopes = exact.sumLnPhiSlopes;
                terms.dLnPhiDT = exact.lnPhi;
                terms.enthalpy = -R * T * T * exact.sumLnPhi;
                terms.heatCapacity = -R * (2.0 * T * exact.sumLnPhi + T * T * slopes[numComponents + 1]);
                terms.enthalpyDp = -R * T * T * slopes[numComponents];
                for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
                    terms.enthalpy += w[compIdx] * cfg.cpTable[compIdx].enthalpyIntegral(T);
                    terms.heatCapacity += w[compIdx] * cfg.cpTable[compIdx].heatCapacity(T);
                    terms.enthalpyDw[compIdx]
                        = cfg.cpTable[compIdx].enthalpyIntegral(T) - R * T * T * slopes[compIdx];
                }
                return;
            }
        }

        auto seeded = [&](const Scalar t) {
            SeededState state;
            state.setPressure(FluidSystem::oilPhaseIdx, pOil);
            state.setPressure(FluidSystem::gasPhaseIdx, pGas);
            state.setTemperature(SearchEval::createVariable(t, 0));
            for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
                state.setMoleFraction(phaseIdx, compIdx, w[compIdx]);
            }
            return state;
        };
        const SeededState atT = seeded(T);
        typename FluidSystem::template ParameterCache<SearchEval> cache(eosRegionIdx);
        const SearchEval sum = BuiltIn::phaseSumLnPhi(atT, cache, phaseIdx);
        for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
            const SearchEval phi = FluidSystem::fugacityCoefficient(atT, cache, phaseIdx, compIdx);
            terms.dLnPhiDT[compIdx] = phi.derivative(0) / phi.value();
        }
        Scalar dLnZBDT = 0.0;
        {
            const SearchEval Z = atT.pressure(phaseIdx) * cache.molarVolume(phaseIdx)
                               / (R * atT.temperature(phaseIdx));
            dLnZBDT = log(Z - cache.B(phaseIdx)).derivative(0);
        }
        const SeededState above = seeded(T + heatCapacityStep);
        typename FluidSystem::template ParameterCache<SearchEval> cacheAbove(eosRegionIdx);
        const Scalar slopeAbove = BuiltIn::phaseSumLnPhi(above, cacheAbove, phaseIdx).derivative(0);

        const Scalar slope = sum.derivative(0);
        Scalar curvature = (slopeAbove - slope) / heatCapacityStep;
        if (centralHeatCapacity) {
            const SeededState below = seeded(T - heatCapacityStep);
            typename FluidSystem::template ParameterCache<SearchEval> cacheBelow(eosRegionIdx);
            const Scalar slopeBelow
                = BuiltIn::phaseSumLnPhi(below, cacheBelow, phaseIdx).derivative(0);
            curvature = (slopeAbove - slopeBelow) / (2.0 * heatCapacityStep);
        }
        terms.enthalpy = -R * T * T * slope;
        terms.heatCapacity = -R * (2.0 * T * slope + T * T * curvature);
        for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
            terms.enthalpy += w[compIdx] * cfg.cpTable[compIdx].enthalpyIntegral(T);
            terms.heatCapacity += w[compIdx] * cfg.cpTable[compIdx].heatCapacity(T);
            terms.enthalpyDw[compIdx] = cfg.cpTable[compIdx].enthalpyIntegral(T)
                                      - R * T * T * (terms.dLnPhiDT[compIdx] + dLnZBDT);
        }
    }

    //! A pure component at saturation: its temperature and the molar
    //! enthalpies of its saturated liquid and vapour.
    struct Saturation
    {
        Scalar temperature;
        Scalar liquidEnthalpy;
        Scalar vapourEnthalpy;
    };

    //! Limit on the iterations of saturationTemperature().
    static constexpr int maxSaturationIterations = 100;

    //! Below this relative difference the liquid and vapour roots of the
    //! cubic are one root.
    static constexpr Scalar singleRoot = 1e-10;

    /*!
     * \brief The saturation temperature of the one component of the feed
     *        at the pressure of fluidState, where the cubic gives that
     *        component equal fugacities on its liquid and vapour roots.
     *
     * g(T) = ln(phi) on the liquid root - ln(phi) on the vapour root, in
     * MixtureEnthalpy's closed form (for one component sum_i w_i ln(phi_i) is
     * ln(phi)); dg/dT = (h_V - h_L) / (R T^2) by AD in T. Newton from Wilson's
     * vapour-pressure estimate, safeguarded by a bracket: a temperature with
     * g < 0, or with the liquid root alone, lies below the saturation
     * temperature; one with g > 0, or with the vapour root alone, above it
     * (one root counts as liquid where its molar volume is below the critical
     * volume of the cubic, Z_c R T_c / p_c). Converged when the step is within
     * 1e-10 K, or the bracket is.
     *
     * \return nothing at or above the critical pressure, or where the
     *         iteration does not converge in [tLo, min(tHi, T_c)]
     */
    template <class FluidState>
    static std::optional<Saturation> saturationTemperature(const FluidState& fluidState,
                                                           const int component,
                                                           const Scalar tLo,
                                                           const Scalar tHi,
                                                           const Config& cfg,
                                                           const unsigned eosRegionIdx)
    {
        using BuiltIn = MixtureEnthalpy<Scalar, FluidSystem>;
        constexpr Scalar R = Constants<Scalar>::R;
        constexpr auto oilPhaseIdx = FluidSystem::oilPhaseIdx;
        constexpr auto gasPhaseIdx = FluidSystem::gasPhaseIdx;
        const Scalar pOil = getValue(fluidState.pressure(oilPhaseIdx));
        const Scalar pGas = getValue(fluidState.pressure(gasPhaseIdx));
        const Scalar tc = FluidSystem::criticalTemperature(component, eosRegionIdx);
        const Scalar pc = FluidSystem::criticalPressure(component, eosRegionIdx);
        const Scalar omega = FluidSystem::acentricFactor(component, eosRegionIdx);
        if (!(pOil < pc) || pOil != pGas) {
            return std::nullopt;
        }
        // Z_c of the cubic: 0.3074 for Peng-Robinson, 1/3 for Soave-Redlich-
        // Kwong; the threshold only orders a one-root temperature.
        const Scalar criticalVolume = 0.32 * R * tc / pc;

        Scalar lower = tLo;
        Scalar upper = std::min(tHi, tc);
        if (!(lower < upper)) {
            return std::nullopt;
        }
        // Wilson: ln(p / p_c) = 5.373 (1 + omega) (1 - T_c / T)
        Scalar T = tc / (1.0 - std::log(pOil / pc) / (5.373 * (1.0 + omega)));
        if (!(T > lower && T < upper)) {
            T = 0.5 * (lower + upper);
        }
        for (int iteration = 0; iteration < maxSaturationIterations; ++iteration) {
            SeededState state;
            state.setPressure(oilPhaseIdx, pOil);
            state.setPressure(gasPhaseIdx, pGas);
            state.setTemperature(SearchEval::createVariable(T, 0));
            for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
                const Scalar w = compIdx == component ? 1.0 : 0.0;
                state.setMoleFraction(oilPhaseIdx, compIdx, w);
                state.setMoleFraction(gasPhaseIdx, compIdx, w);
            }
            typename FluidSystem::template ParameterCache<SearchEval> cache(eosRegionIdx);
            SearchEval onLiquidRoot;
            SearchEval onVapourRoot;
            try {
                onLiquidRoot = BuiltIn::phaseSumLnPhi(state, cache, oilPhaseIdx);
                onVapourRoot = BuiltIn::phaseSumLnPhi(state, cache, gasPhaseIdx);
            }
            catch (const std::runtime_error&) {
                return std::nullopt;
            }
            const Scalar vLiquid = cache.molarVolume(oilPhaseIdx).value();
            const Scalar vVapour = cache.molarVolume(gasPhaseIdx).value();
            Scalar next;
            if (std::abs(vVapour - vLiquid) <= singleRoot * vVapour) {
                if (vLiquid < criticalVolume) {
                    lower = T;
                }
                else {
                    upper = T;
                }
                next = 0.5 * (lower + upper);
            }
            else {
                const Scalar g = onLiquidRoot.value() - onVapourRoot.value();
                const Scalar slope = onLiquidRoot.derivative(0) - onVapourRoot.derivative(0);
                if (g <= 0.0) {
                    lower = T;
                }
                if (g >= 0.0) {
                    upper = T;
                }
                const Scalar step = slope > 0.0 ? -g / slope : 0.0;
                if (g == 0.0 || (slope > 0.0 && std::abs(step) <= 1e-10)) {
                    // The answer is T, where h_L and h_V are evaluated; the
                    // last step, within 1e-10 K, would move them by about
                    // 1e-8 J/mol.
                    const Scalar hIdeal = cfg.cpTable[component].enthalpyIntegral(T);
                    return Saturation{T, hIdeal - R * T * T * onLiquidRoot.derivative(0),
                                      hIdeal - R * T * T * onVapourRoot.derivative(0)};
                }
                next = T + step;
                if (!(slope > 0.0) || !(next > lower && next < upper)) {
                    next = 0.5 * (lower + upper);
                }
            }
            if (upper - lower <= 1e-10) {
                return std::nullopt;
            }
            T = next;
        }
        return std::nullopt;
    }

    //! A feed whose largest mole fraction is at least 1 - nearPureFeed is
    //! started from the saturation state of that component where its
    //! enthalpy lies in that component's two-phase region (narrow boiling).
    static constexpr Scalar nearPureFeed = 5e-2;

    //! The saturation state of the main component of a pure or near-pure
    //! feed, with the start of the combined Newton stage there.
    struct SaturationStart
    {
        Saturation saturation;
        int component;
        bool pure;                 //!< every other mole fraction is zero
        Scalar liquidFraction;     //!< lever rule on the enthalpy
        std::array<Scalar, numComponents> x{};
        std::array<Scalar, numComponents> y{};
    };

    /*!
     * \brief The saturation state of the main component of the feed, where
     *        that component makes up all of it (pure) or at least
     *        1 - nearPureFeed of it, and hSpec lies between the enthalpies
     *        of its saturated liquid and vapour (saturationTemperature()).
     *        The liquid fraction is the lever rule on the enthalpy,
     *        L = (h_V - hSpec) / (h_V - h_L). A pure feed has x = y = z; a
     *        near-pure one the compositions of Wilson's ratios at the
     *        saturation temperature and that L, each normalised.
     *
     * \return nothing for another feed, at or above the critical pressure,
     *         where hSpec lies outside (h_L, h_V), or where the saturation
     *         temperature lies outside [tLo, tHi]
     */
    template <class FluidState>
    static std::optional<SaturationStart> saturationStart(const FluidState& fluidState,
                                                          const Scalar hSpec,
                                                          const Scalar tLo,
                                                          const Scalar tHi,
                                                          const Config& cfg,
                                                          const unsigned eosRegionIdx)
    {
        std::array<Scalar, numComponents> z{};
        int component = 0;
        int present = 0;
        for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
            z[compIdx] = getValue(fluidState.moleFraction(compIdx));
            if (!(z[compIdx] >= 0.0)) {
                return std::nullopt;
            }
            present += z[compIdx] > 0.0;
            if (z[compIdx] > z[component]) {
                component = compIdx;
            }
        }
        const bool pure = present == 1;
        if (!pure && !(z[component] >= 1.0 - nearPureFeed)) {
            return std::nullopt;
        }
        const auto saturation = saturationTemperature(fluidState, component, tLo, tHi, cfg,
                                                      eosRegionIdx);
        if (!saturation || !(saturation->vapourEnthalpy > saturation->liquidEnthalpy)
            || !(hSpec > saturation->liquidEnthalpy && hSpec < saturation->vapourEnthalpy))
        {
            return std::nullopt;
        }
        SaturationStart start{*saturation, component, pure,
                              (saturation->vapourEnthalpy - hSpec)
                                  / (saturation->vapourEnthalpy - saturation->liquidEnthalpy)};
        if (pure) {
            start.x = z;
            start.y = z;
            return start;
        }
        // Wilson's ratios at the saturation temperature.
        const Scalar T = saturation->temperature;
        const Scalar p = getValue(fluidState.pressure(FluidSystem::oilPhaseIdx));
        const Scalar L = start.liquidFraction;
        Scalar sumX = 0.0;
        Scalar sumY = 0.0;
        for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
            const Scalar tc = FluidSystem::criticalTemperature(compIdx, eosRegionIdx);
            const Scalar pc = FluidSystem::criticalPressure(compIdx, eosRegionIdx);
            const Scalar omega = FluidSystem::acentricFactor(compIdx, eosRegionIdx);
            const Scalar K = pc / p * std::exp(5.373 * (1.0 + omega) * (1.0 - tc / T));
            start.x[compIdx] = z[compIdx] / (L + (1.0 - L) * K);
            start.y[compIdx] = K * start.x[compIdx];
            sumX += start.x[compIdx];
            sumY += start.y[compIdx];
        }
        for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
            start.x[compIdx] /= sumX;
            start.y[compIdx] /= sumY;
        }
        return start;
    }

    /*!
     * \brief The answer for a pure feed in its two-phase region: the
     *        saturation temperature, the liquid fraction of the lever rule,
     *        both phases at the feed composition, each with the fugacity
     *        coefficients of its own cubic root, and K = 1. The state's
     *        derivatives are not set (values only, as for every stage).
     */
    template <class FluidState>
    static bool setPureSplit(FluidState& fluidState,
                             const SaturationStart& start,
                             const unsigned eosRegionIdx)
    {
        using ValueType = typename FluidState::ValueType;
        ScalarState values;
        values.setPressure(FluidSystem::oilPhaseIdx,
                           getValue(fluidState.pressure(FluidSystem::oilPhaseIdx)));
        values.setPressure(FluidSystem::gasPhaseIdx,
                           getValue(fluidState.pressure(FluidSystem::gasPhaseIdx)));
        values.setTemperature(start.saturation.temperature);
        for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
            values.setMoleFraction(FluidSystem::oilPhaseIdx, compIdx, start.x[compIdx]);
            values.setMoleFraction(FluidSystem::gasPhaseIdx, compIdx, start.y[compIdx]);
        }
        typename FluidSystem::template ParameterCache<Scalar> cache(eosRegionIdx);
        std::array<std::array<Scalar, numComponents>, 2> phi{};
        try {
            for (const auto phaseIdx : {FluidSystem::oilPhaseIdx, FluidSystem::gasPhaseIdx}) {
                cache.updatePhase(values, phaseIdx);
                for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
                    phi[phaseIdx == FluidSystem::oilPhaseIdx ? 0 : 1][compIdx]
                        = FluidSystem::fugacityCoefficient(values, cache, phaseIdx, compIdx);
                }
            }
        }
        catch (const std::runtime_error&) {
            return false;
        }
        for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
            fluidState.setFugacityCoefficient(FluidSystem::oilPhaseIdx, compIdx,
                                              ValueType(phi[0][compIdx]));
            fluidState.setFugacityCoefficient(FluidSystem::gasPhaseIdx, compIdx,
                                              ValueType(phi[1][compIdx]));
        }
        fluidState.setTemperature(ValueType(start.saturation.temperature));
        fluidState.setLvalue(ValueType(start.liquidFraction));
        for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
            fluidState.setMoleFraction(FluidSystem::oilPhaseIdx, compIdx, ValueType(start.x[compIdx]));
            fluidState.setMoleFraction(FluidSystem::gasPhaseIdx, compIdx, ValueType(start.y[compIdx]));
            fluidState.setKvalue(compIdx, ValueType(1.0));
        }
        return true;
    }

    /*!
     * \brief r = H(T) - hSpec of the overall composition of state as one
     *        phase on its stable cubic root, as mixtureEnthalpy() takes it
     *        for a single-phase state, with dH/dT at fixed composition.
     *
     * A fluid system with phaseTemperatureDerivatives() takes both roots on
     * values and the enthalpy and the heat capacity of the stable one
     * exactly from the same update. Otherwise both roots are evaluated once
     * with temperature as the one AD variable, and the stable one once more
     * 1 mK higher for the residual heat capacity: three updates of a phase,
     * where the enthalpy and a central difference of it take six.
     *
     * \return the trial, or nothing where it cannot be evaluated
     */
    static std::optional<SlopedTrial> onePhaseTrial(const SearchState& state,
                                                    const Scalar T,
                                                    const Scalar hSpec,
                                                    const Config& cfg,
                                                    const unsigned eosRegionIdx)
    {
        using BuiltIn = MixtureEnthalpy<Scalar, FluidSystem>;
        constexpr Scalar R = Constants<Scalar>::R;
        constexpr auto oilPhaseIdx = FluidSystem::oilPhaseIdx;
        constexpr auto gasPhaseIdx = FluidSystem::gasPhaseIdx;
        try {
            if constexpr (requires { typename FluidSystem::PhaseTemperatureDerivatives; }) {
                ScalarState values;
                values.setPressure(oilPhaseIdx, state.pressure(oilPhaseIdx).value());
                values.setPressure(gasPhaseIdx, state.pressure(gasPhaseIdx).value());
                values.setTemperature(T);
                for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
                    const Scalar z = state.moleFraction(compIdx).value();
                    values.setMoleFraction(oilPhaseIdx, compIdx, z);
                    values.setMoleFraction(gasPhaseIdx, compIdx, z);
                }
                typename FluidSystem::template ParameterCache<Scalar> valueCache(eosRegionIdx);
                valueCache.updatePhase(values, oilPhaseIdx);
                valueCache.updatePhase(values, gasPhaseIdx);
                const unsigned root
                    = BuiltIn::phaseSumLnPhiOfCache(values, valueCache, oilPhaseIdx)
                              <= BuiltIn::phaseSumLnPhiOfCache(values, valueCache, gasPhaseIdx)
                          ? oilPhaseIdx
                          : gasPhaseIdx;
                typename FluidSystem::PhaseTemperatureDerivatives exact;
                if (FluidSystem::phaseTemperatureDerivatives(values, valueCache, root, exact)) {
                    Scalar h = -R * T * T * exact.sumLnPhi;
                    Scalar cp = -R * (2.0 * T * exact.sumLnPhi
                                      + T * T * exact.sumLnPhiSlopes[numComponents + 1]);
                    for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
                        const Scalar z = state.moleFraction(compIdx).value();
                        h += z * cfg.cpTable[compIdx].enthalpyIntegral(T);
                        cp += z * cfg.cpTable[compIdx].heatCapacity(T);
                    }
                    const Scalar r = h - hSpec;
                    if (!std::isfinite(r)) {
                        return std::nullopt;
                    }
                    return SlopedTrial{Trial{T, r},
                                       std::isfinite(cp) ? std::optional<Scalar>(cp) : std::nullopt};
                }
            }
            auto seeded = [&](const Scalar t) {
                SeededState s;
                s.setPressure(oilPhaseIdx, state.pressure(oilPhaseIdx).value());
                s.setPressure(gasPhaseIdx, state.pressure(gasPhaseIdx).value());
                s.setTemperature(SearchEval::createVariable(t, 0));
                for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
                    const Scalar z = state.moleFraction(compIdx).value();
                    s.setMoleFraction(oilPhaseIdx, compIdx, z);
                    s.setMoleFraction(gasPhaseIdx, compIdx, z);
                }
                return s;
            };
            const SeededState atT = seeded(T);
            typename FluidSystem::template ParameterCache<SearchEval> cache(eosRegionIdx);
            const SearchEval onLiquidRoot = BuiltIn::phaseSumLnPhi(atT, cache, oilPhaseIdx);
            const SearchEval onVapourRoot = BuiltIn::phaseSumLnPhi(atT, cache, gasPhaseIdx);
            const bool liquidRoot = onLiquidRoot.value() <= onVapourRoot.value();
            const Scalar slope = (liquidRoot ? onLiquidRoot : onVapourRoot).derivative(0);
            const SeededState above = seeded(T + heatCapacityStep);
            typename FluidSystem::template ParameterCache<SearchEval> cacheAbove(eosRegionIdx);
            const Scalar slopeAbove
                = BuiltIn::phaseSumLnPhi(above, cacheAbove, liquidRoot ? oilPhaseIdx : gasPhaseIdx)
                      .derivative(0);
            Scalar h = -R * T * T * slope;
            Scalar cp = -R * (2.0 * T * slope + T * T * (slopeAbove - slope) / heatCapacityStep);
            for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
                const Scalar z = state.moleFraction(compIdx).value();
                h += z * cfg.cpTable[compIdx].enthalpyIntegral(T);
                cp += z * cfg.cpTable[compIdx].heatCapacity(T);
            }
            const Scalar r = h - hSpec;
            if (!std::isfinite(r)) {
                return std::nullopt;
            }
            return SlopedTrial{Trial{T, r},
                               std::isfinite(cp) ? std::optional<Scalar>(cp) : std::nullopt};
        }
        catch (const std::runtime_error&) {
            return std::nullopt;
        }
        catch (const Dune::FMatrixError&) {
            return std::nullopt;
        }
    }

    //! The molar enthalpy [J/mol] of phase composition w on the cubic root
    //! of phase rootIdx at (p, T) (both phase pressures p), as
    //! mixtureEnthalpy() takes it.
    static Scalar phaseEnthalpyAt(const std::array<Scalar, numComponents>& w,
                                  const unsigned rootIdx,
                                  const Scalar p,
                                  const Scalar T,
                                  const Config& cfg,
                                  const unsigned eosRegionIdx)
    {
        using BuiltIn = MixtureEnthalpy<Scalar, FluidSystem>;
        SeededState state;
        state.setPressure(FluidSystem::oilPhaseIdx, p);
        state.setPressure(FluidSystem::gasPhaseIdx, p);
        state.setTemperature(SearchEval::createVariable(T, 0));
        for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
            state.setMoleFraction(rootIdx, compIdx, w[compIdx]);
        }
        typename FluidSystem::template ParameterCache<SearchEval> cache(eosRegionIdx);
        Scalar h = -Constants<Scalar>::R * T * T
                 * BuiltIn::phaseSumLnPhi(state, cache, rootIdx).derivative(0);
        for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
            h += w[compIdx] * cfg.cpTable[compIdx].enthalpyIntegral(T);
        }
        return h;
    }

    //! d ln(phi_i)/dp of phase composition w on the root of phaseIdx at (p, T).
    static std::array<Scalar, numComponents>
    lnPhiPressureDerivatives(const std::array<Scalar, numComponents>& w,
                             const unsigned phaseIdx,
                             const Scalar p,
                             const Scalar T,
                             const unsigned eosRegionIdx)
    {
        ScalarState values;
        values.setPressure(FluidSystem::oilPhaseIdx, p);
        values.setPressure(FluidSystem::gasPhaseIdx, p);
        values.setTemperature(T);
        for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
            values.setMoleFraction(phaseIdx, compIdx, w[compIdx]);
        }
        typename FluidSystem::template ParameterCache<Scalar> cache(eosRegionIdx);
        cache.updatePhase(values, phaseIdx);
        std::array<Scalar, numComponents> phi{};
        std::array<Scalar, numComponents> dLnPhiDp{};
        FluidSystem::fugacityCoefficientsAndDerivatives(
            values, cache, phaseIdx, phi,
            static_cast<std::array<std::array<Scalar, numComponents>, numComponents>*>(nullptr),
            &dLnPhiDp);
        return dLnPhiDp;
    }

    //! Step of the central differences in pressure, relative to p, where
    //! phaseTerms() has no exact d h / d p.
    static constexpr Scalar relativePressureStep = 1e-6;

    //! d h / d p of phase root with composition w at (p, T): the exact one of
    //! terms (phaseTerms() of that phase) where it has one, else a central
    //! difference.
    static Scalar enthalpyPressureDerivative(const PhaseTerms& terms,
                                             const std::array<Scalar, numComponents>& w,
                                             const unsigned root,
                                             const Scalar p,
                                             const Scalar T,
                                             const Config& cfg,
                                             const unsigned eosRegionIdx)
    {
        if (std::isfinite(terms.enthalpyDp)) {
            return terms.enthalpyDp;
        }
        const Scalar dp = relativePressureStep * p;
        return (phaseEnthalpyAt(w, root, p + dp, T, cfg, eosRegionIdx)
                - phaseEnthalpyAt(w, root, p - dp, T, cfg, eosRegionIdx))
             / (2.0 * dp);
    }

    template <class FluidState>
    static std::optional<Sensitivities> sensitivities_(const FluidState& fluidState,
                                                       const Config& cfg,
                                                       const unsigned eosRegionIdx)
    {
        constexpr int n = numComponents;
        constexpr auto oilPhaseIdx = FluidSystem::oilPhaseIdx;
        constexpr auto gasPhaseIdx = FluidSystem::gasPhaseIdx;
        constexpr Scalar R = Constants<Scalar>::R;
        const Scalar p = getValue(fluidState.pressure(oilPhaseIdx));
        const Scalar T = getValue(fluidState.temperature(0));
        const Scalar L = getValue(fluidState.L());
        std::array<Scalar, n> z{};
        std::array<Scalar, n> x{};
        std::array<Scalar, n> y{};
        for (int compIdx = 0; compIdx < n; ++compIdx) {
            z[compIdx] = getValue(fluidState.moleFraction(compIdx));
            x[compIdx] = getValue(fluidState.moleFraction(oilPhaseIdx, compIdx));
            y[compIdx] = getValue(fluidState.moleFraction(gasPhaseIdx, compIdx));
        }
        Sensitivities result;
        const bool twoPhase = L > 0.0 && L < 1.0;

        if (!twoPhase) {
            // One phase: H(T, p, z) = h on the stable root.
            SearchState state;
            state.setPressure(oilPhaseIdx, p);
            state.setPressure(gasPhaseIdx, p);
            for (int compIdx = 0; compIdx < n; ++compIdx) {
                state.setMoleFraction(compIdx, z[compIdx]);
            }
            const auto trial = onePhaseTrial(state, T, 0.0, cfg, eosRegionIdx);
            if (!trial || !trial->slope || !(*trial->slope > 0.0)) {
                return std::nullopt;
            }
            const Scalar cp = *trial->slope;
            // The stable root at T, as onePhaseTrial() picked it.
            const auto rootOf = [&]() {
                SeededState s;
                s.setPressure(oilPhaseIdx, p);
                s.setPressure(gasPhaseIdx, p);
                s.setTemperature(SearchEval::createVariable(T, 0));
                for (int compIdx = 0; compIdx < n; ++compIdx) {
                    s.setMoleFraction(oilPhaseIdx, compIdx, z[compIdx]);
                    s.setMoleFraction(gasPhaseIdx, compIdx, z[compIdx]);
                }
                typename FluidSystem::template ParameterCache<SearchEval> cache(eosRegionIdx);
                using BuiltIn = MixtureEnthalpy<Scalar, FluidSystem>;
                const auto onLiquid = BuiltIn::phaseSumLnPhi(s, cache, oilPhaseIdx);
                const auto onVapour = BuiltIn::phaseSumLnPhi(s, cache, gasPhaseIdx);
                return onLiquid.value() <= onVapour.value() ? oilPhaseIdx : gasPhaseIdx;
            };
            const unsigned root = rootOf();
            PhaseTerms terms;
            phaseTerms(fluidState, root, z, T, cfg, eosRegionIdx, terms, true);
            const Scalar dHdp = enthalpyPressureDerivative(terms, z, root, p, T, cfg, eosRegionIdx);
            result.dTdh = 1.0 / cp;
            result.dTdp = -dHdp / cp;
            const auto partial = [&](const int compIdx) {
                return cfg.cpTable[compIdx].enthalpyIntegral(T)
                     - R * T * T * terms.dLnPhiDT[compIdx];
            };
            for (int compIdx = 0; compIdx + 1 < n; ++compIdx) {
                result.dTdz[compIdx] = -(partial(compIdx) - partial(n - 1)) / cp;
            }
            return result;
        }

        int present = 0;
        for (const Scalar w : z) {
            present += w > 0.0;
        }
        if (present == 1) {
            // One component at saturation.
            const Scalar hL = phaseEnthalpyAt(x, oilPhaseIdx, p, T, cfg, eosRegionIdx);
            const Scalar hV = phaseEnthalpyAt(y, gasPhaseIdx, p, T, cfg, eosRegionIdx);
            PhaseTerms liquid;
            PhaseTerms vapour;
            phaseTerms(fluidState, oilPhaseIdx, x, T, cfg, eosRegionIdx, liquid, true);
            phaseTerms(fluidState, gasPhaseIdx, y, T, cfg, eosRegionIdx, vapour, true);
            const auto dLiquid = lnPhiPressureDerivatives(x, oilPhaseIdx, p, T, eosRegionIdx);
            const auto dVapour = lnPhiPressureDerivatives(y, gasPhaseIdx, p, T, eosRegionIdx);
            int component = 0;
            for (int compIdx = 0; compIdx < n; ++compIdx) {
                if (z[compIdx] > 0.0) {
                    component = compIdx;
                }
            }
            // g = ln phi_L - ln phi_V = 0 along the saturation line.
            const Scalar gT = liquid.dLnPhiDT[component] - vapour.dLnPhiDT[component];
            const Scalar gp = dLiquid[component] - dVapour[component];
            const Scalar dTsat = -gp / gT;
            const auto alongSaturation = [&](const std::array<Scalar, n>& w, const unsigned root,
                                             const PhaseTerms& terms) {
                const Scalar dHdp
                    = enthalpyPressureDerivative(terms, w, root, p, T, cfg, eosRegionIdx);
                return dHdp + terms.heatCapacity * dTsat;
            };
            const Scalar dhL = alongSaturation(x, oilPhaseIdx, liquid);
            const Scalar dhV = alongSaturation(y, gasPhaseIdx, vapour);
            result.dTdh = 0.0;
            result.dTdp = dTsat;
            result.dLdh = 1.0 / (hL - hV);
            result.dLdp = -(L * dhL + (1.0 - L) * dhV) / (hL - hV);
            result.dTdz.fill(std::numeric_limits<Scalar>::quiet_NaN());
            result.dLdz.fill(std::numeric_limits<Scalar>::quiet_NaN());
            return result;
        }

        // Two phases: the implicit function theorem on the combined Newton
        // equations at the answer.
        constexpr int liquidFractionIdx = 2 * n;
        constexpr int temperatureIdx = 2 * n + 1;
        Dune::FieldMatrix<Scalar, numSplitUnknowns, numSplitUnknowns> jacobian;
        Dune::FieldVector<Scalar, numSplitUnknowns> residual;
        assembleSplit(fluidState, z, x, y, L, T, Scalar(0.0), cfg, eosRegionIdx, jacobian,
                      residual, /*centralHeatCapacity=*/true);
        jacobian.invert();

        // dF/dp at fixed (x, y, L, T): the fugacity rows and the enthalpy row.
        Dune::FieldVector<Scalar, numSplitUnknowns> dFdp(0.0);
        {
            PhaseTerms liquid;
            PhaseTerms vapour;
            phaseTerms(fluidState, oilPhaseIdx, x, T, cfg, eosRegionIdx, liquid, true);
            phaseTerms(fluidState, gasPhaseIdx, y, T, cfg, eosRegionIdx, vapour, true);
            const auto dLiquid = lnPhiPressureDerivatives(x, oilPhaseIdx, p, T, eosRegionIdx);
            const auto dVapour = lnPhiPressureDerivatives(y, gasPhaseIdx, p, T, eosRegionIdx);
            for (int compIdx = 0; compIdx < n; ++compIdx) {
                dFdp[n + compIdx] = x[compIdx] * liquid.phi[compIdx] * dLiquid[compIdx]
                                  - y[compIdx] * vapour.phi[compIdx] * dVapour[compIdx];
            }
            const Scalar dhL
                = enthalpyPressureDerivative(liquid, x, oilPhaseIdx, p, T, cfg, eosRegionIdx);
            const Scalar dhV
                = enthalpyPressureDerivative(vapour, y, gasPhaseIdx, p, T, cfg, eosRegionIdx);
            dFdp[temperatureIdx] = L * dhL + (1.0 - L) * dhV;
        }
        // ds/dtheta = -J^{-1} dF/dtheta: the rows of J^{-1} for L and T.
        const auto solved = [&](const int row, const Dune::FieldVector<Scalar, numSplitUnknowns>& rhs) {
            Scalar v = 0.0;
            for (int col = 0; col < numSplitUnknowns; ++col) {
                v -= jacobian[row][col] * rhs[col];
            }
            return v;
        };
        Dune::FieldVector<Scalar, numSplitUnknowns> dFdh(0.0);
        dFdh[temperatureIdx] = -1.0;
        result.dTdh = solved(temperatureIdx, dFdh);
        result.dLdh = solved(liquidFractionIdx, dFdh);
        result.dTdp = solved(temperatureIdx, dFdp);
        result.dLdp = solved(liquidFractionIdx, dFdp);
        for (int compIdx = 0; compIdx + 1 < n; ++compIdx) {
            // The balance rows L x + (1 - L) y - z: dF/dz along e_i - e_{n-1}.
            Dune::FieldVector<Scalar, numSplitUnknowns> dFdz(0.0);
            dFdz[compIdx] = -1.0;
            dFdz[n - 1] = 1.0;
            result.dTdz[compIdx] = solved(temperatureIdx, dFdz);
            result.dLdz[compIdx] = solved(liquidFractionIdx, dFdz);
        }
        return result;
    }

    /*!
     * \brief The Jacobian and residual of the combined Newton iteration at
     *        (x, y, L, T), as splitNewton() forms them by AD, from the
     *        analytic composition derivatives of the fugacity coefficients
     *        and temperature-seeded evaluations (phaseTerms()).
     *
     * The residuals are the same equations. In the enthalpy row,
     * d h / d w_j = h_j^ig - R T^2 (d ln(phi_j)/dT + d ln(Z - B)/dT) (see
     * PhaseTerms), with the fugacity coefficients as the fluid system limits
     * them; the residual heat capacity is a one-sided difference. Both enter
     * the Jacobian only: the residual decides convergence.
     */
    template <class FluidState, class Matrix, class Vector>
    static void assembleSplit(const FluidState& fluidState,
                              const std::array<Scalar, numComponents>& z,
                              const std::array<Scalar, numComponents>& x,
                              const std::array<Scalar, numComponents>& y,
                              const Scalar L,
                              const Scalar T,
                              const Scalar hSpec,
                              const Config& cfg,
                              const unsigned eosRegionIdx,
                              Matrix& jacobian,
                              Vector& residual,
                              const bool centralHeatCapacity = false)
    {
        constexpr int liquidFractionIdx = 2 * numComponents;
        constexpr int temperatureIdx = 2 * numComponents + 1;
        const Scalar pOil = getValue(fluidState.pressure(FluidSystem::oilPhaseIdx));
        const Scalar pGas = getValue(fluidState.pressure(FluidSystem::gasPhaseIdx));
        const Scalar gasScale = pGas / pOil;

        PhaseTerms liquid;
        PhaseTerms vapour;
        phaseTerms(fluidState, FluidSystem::oilPhaseIdx, x, T, cfg, eosRegionIdx, liquid,
                   centralHeatCapacity);
        phaseTerms(fluidState, FluidSystem::gasPhaseIdx, y, T, cfg, eosRegionIdx, vapour,
                   centralHeatCapacity);

        jacobian = 0.0;
        Scalar sumX = 0.0;
        Scalar sumY = 0.0;
        for (int i = 0; i < numComponents; ++i) {
            const int balance = i;
            residual[balance] = L * x[i] + (1.0 - L) * y[i] - z[i];
            jacobian[balance][i] = L;
            jacobian[balance][numComponents + i] = 1.0 - L;
            jacobian[balance][liquidFractionIdx] = x[i] - y[i];

            const int fugacity = numComponents + i;
            residual[fugacity] = x[i] * liquid.phi[i] - gasScale * y[i] * vapour.phi[i];
            for (int j = 0; j < numComponents; ++j) {
                jacobian[fugacity][j]
                    = liquid.phi[i] * ((i == j ? 1.0 : 0.0) + x[i] * liquid.dLnPhi[i][j]);
                jacobian[fugacity][numComponents + j]
                    = -gasScale * vapour.phi[i] * ((i == j ? 1.0 : 0.0) + y[i] * vapour.dLnPhi[i][j]);
            }
            jacobian[fugacity][temperatureIdx]
                = x[i] * liquid.phi[i] * liquid.dLnPhiDT[i]
                - gasScale * y[i] * vapour.phi[i] * vapour.dLnPhiDT[i];

            jacobian[liquidFractionIdx][i] = 1.0;
            jacobian[liquidFractionIdx][numComponents + i] = -1.0;
            sumX += x[i];
            sumY += y[i];

            jacobian[temperatureIdx][i] = L * liquid.enthalpyDw[i];
            jacobian[temperatureIdx][numComponents + i] = (1.0 - L) * vapour.enthalpyDw[i];
        }
        residual[liquidFractionIdx] = sumX - sumY;
        residual[temperatureIdx] = L * liquid.enthalpy + (1.0 - L) * vapour.enthalpy - hSpec;
        jacobian[temperatureIdx][liquidFractionIdx] = liquid.enthalpy - vapour.enthalpy;
        jacobian[temperatureIdx][temperatureIdx]
            = L * liquid.heatCapacity + (1.0 - L) * vapour.heatCapacity;
    }

    /*!
     * \brief Combined Newton iteration on the phase split and the
     *        temperature, from the two-phase split (x, y, L) at T.
     *
     * The equations are those of the Newton iteration of PTFlash (component
     * balances, equal fugacities scaled by the pressure, closure) and
     * H(x, y, L, T) = hSpec under the eos_departure model, with the phase
     * enthalpies of MixtureEnthalpy::departurePhaseEnthalpy. The step is
     * damped to keep the mole fractions positive and to move T by at most
     * maxNewtonStep; L is not bounded. The split is neither checked for
     * stability nor labelled: near a critical point the iteration can end
     * with the two phases exchanged. The caller verifies the solution with a
     * flash that starts from its own initial K, not from this split.
     *
     * \return T after the last step, and L, where the flash equations hold to
     *         ptTolerance and that step is within cfg.temperatureTolerance;
     *         nothing where T leaves [tLo, tHi], the Jacobian is singular, a
     *         value is not finite, the phases coincide, or maxSplitIterations
     *         is reached
     */
    template <class FluidState>
    static std::optional<SplitSolution> splitNewton(const FluidState& fluidState,
                                                    const std::array<Scalar, numComponents>& x,
                                                    const std::array<Scalar, numComponents>& y,
                                                    const Scalar L,
                                                    const Scalar T,
                                                    const Scalar hSpec,
                                                    const Scalar tLo,
                                                    const Scalar tHi,
                                                    const Config& cfg,
                                                    const Scalar ptTolerance,
                                                    const unsigned eosRegionIdx)
    {
        // The analytic Jacobian first; where its iteration does not converge
        // (near a critical point the two can take different paths), the AD
        // one from the same start.
        if (analyticFugacityDerivatives && cfg.analyticSplit) {
            if (auto solution = splitNewtonWith(fluidState, x, y, L, T, hSpec, tLo, tHi, cfg,
                                                ptTolerance, eosRegionIdx, true)) {
                return solution;
            }
        }
        return splitNewtonWith(fluidState, x, y, L, T, hSpec, tLo, tHi, cfg, ptTolerance,
                               eosRegionIdx, false);
    }

    //! splitNewton() with the analytic Jacobian (assembleSplit()) or by AD.
    template <class FluidState>
    static std::optional<SplitSolution> splitNewtonWith(const FluidState& fluidState,
                                                        std::array<Scalar, numComponents> x,
                                                        std::array<Scalar, numComponents> y,
                                                        Scalar L,
                                                        Scalar T,
                                                        const Scalar hSpec,
                                                        const Scalar tLo,
                                                        const Scalar tHi,
                                                        const Config& cfg,
                                                        const Scalar ptTolerance,
                                                        const unsigned eosRegionIdx,
                                                        const bool analytic)
    {
        constexpr int liquidFractionIdx = 2 * numComponents;
        constexpr int temperatureIdx = 2 * numComponents + 1;
        constexpr auto oilPhaseIdx = FluidSystem::oilPhaseIdx;
        constexpr auto gasPhaseIdx = FluidSystem::gasPhaseIdx;
        using BuiltIn = MixtureEnthalpy<Scalar, FluidSystem>;

        const Scalar pressure = getValue(fluidState.pressure(oilPhaseIdx));
        std::array<Scalar, numComponents> z{};
        for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
            z[compIdx] = getValue(fluidState.moleFraction(compIdx));
        }

        SplitState state;
        state.setPressure(oilPhaseIdx, pressure);
        state.setPressure(gasPhaseIdx, getValue(fluidState.pressure(gasPhaseIdx)));

        Dune::FieldMatrix<Scalar, numSplitUnknowns, numSplitUnknowns> jacobian;
        Dune::FieldVector<Scalar, numSplitUnknowns> residual;
        Dune::FieldVector<Scalar, numSplitUnknowns> step;
        auto setRow = [&](const int row, const SplitEval& equation) {
            residual[row] = equation.value();
            for (int col = 0; col < numSplitUnknowns; ++col) {
                jacobian[row][col] = equation.derivative(col);
            }
        };
        for (int iteration = 0; iteration < maxSplitIterations; ++iteration) {
            OPM_FLASH_COUNT(phSplitIterations);
            if (!(T >= tLo && T <= tHi)) {
                return std::nullopt;
            }
            if (analytic) {
                if constexpr (analyticFugacityDerivatives) {
                    try {
                        assembleSplit(fluidState, z, x, y, L, T, hSpec, cfg, eosRegionIdx,
                                      jacobian, residual);
                        jacobian.solve(step, residual);
                    }
                    catch (const std::runtime_error&) {
                        return std::nullopt;
                    }
                    catch (const Dune::FMatrixError&) {
                        return std::nullopt;
                    }
                }
            }
            else {
            state.setTemperature(SplitEval::createVariable(T, temperatureIdx));
            for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
                state.setMoleFraction(oilPhaseIdx, compIdx,
                                      SplitEval::createVariable(x[compIdx], compIdx));
                state.setMoleFraction(gasPhaseIdx, compIdx,
                                      SplitEval::createVariable(y[compIdx],
                                                                numComponents + compIdx));
            }
            const SplitEval liquidFraction = SplitEval::createVariable(L, liquidFractionIdx);
            state.setLvalue(liquidFraction);

            try {
                typename FluidSystem::template ParameterCache<SplitEval> paramCache(eosRegionIdx);
                for (const auto phaseIdx : {oilPhaseIdx, gasPhaseIdx}) {
                    paramCache.updatePhase(state, phaseIdx);
                    for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
                        state.setFugacityCoefficient(phaseIdx, compIdx,
                            FluidSystem::fugacityCoefficient(state, paramCache, phaseIdx, compIdx));
                    }
                }

                SplitEval sumX = 0.0;
                SplitEval sumY = 0.0;
                for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
                    const SplitEval& xi = state.moleFraction(oilPhaseIdx, compIdx);
                    const SplitEval& yi = state.moleFraction(gasPhaseIdx, compIdx);
                    setRow(compIdx, liquidFraction * xi + (1.0 - liquidFraction) * yi - z[compIdx]);
                    setRow(numComponents + compIdx,
                           (state.fugacity(oilPhaseIdx, compIdx)
                            - state.fugacity(gasPhaseIdx, compIdx)) / pressure);
                    sumX += xi;
                    sumY += yi;
                }
                setRow(liquidFractionIdx, sumX - sumY);
                const SplitEval hOil = BuiltIn::departurePhaseEnthalpy(state, oilPhaseIdx,
                                                                       cfg.cpTable, eosRegionIdx);
                const SplitEval hGas = BuiltIn::departurePhaseEnthalpy(state, gasPhaseIdx,
                                                                       cfg.cpTable, eosRegionIdx);
                setRow(temperatureIdx,
                       liquidFraction * hOil + (1.0 - liquidFraction) * hGas - hSpec);
                jacobian.solve(step, residual);
            }
            catch (const std::runtime_error&) {
                return std::nullopt;
            }
            catch (const Dune::FMatrixError&) {
                return std::nullopt;
            }
            }
            const auto isFinite = [](const Scalar v) { return std::isfinite(v); };
            if (!std::ranges::all_of(step, isFinite)) {
                return std::nullopt;
            }

            Scalar flashNorm = 0.0;
            for (int row = 0; row < temperatureIdx; ++row) {
                flashNorm += residual[row] * residual[row];
            }
            if (std::sqrt(flashNorm) < ptTolerance
                && std::abs(step[temperatureIdx]) <= cfg.temperatureTolerance)
            {
                if (phasesCoincide(x, y)) {
                    return std::nullopt;
                }
                // As in newton(), the last step costs no evaluation and makes
                // the residual at the solution quadratically small.
                SplitSolution solution{std::clamp(T - step[temperatureIdx], tLo, tHi), L};
                for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
                    solution.ratios[compIdx] = y[compIdx] / x[compIdx];
                }
                return solution;
            }

            // A component absent from the feed stays absent from both phases
            // (a start from a saturation state carries such components): its
            // step, zero up to round-off, neither limits the others nor moves
            // it.
            const auto absent = [&](const int compIdx) {
                return z[compIdx] == 0.0 && x[compIdx] == 0.0 && y[compIdx] == 0.0;
            };
            Scalar alpha = 1.0;
            for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
                if (absent(compIdx)) {
                    continue;
                }
                if (x[compIdx] - step[compIdx] <= 0.0) {
                    alpha = std::min(alpha, Scalar(0.9) * x[compIdx] / step[compIdx]);
                }
                const Scalar dy = step[numComponents + compIdx];
                if (y[compIdx] - dy <= 0.0) {
                    alpha = std::min(alpha, Scalar(0.9) * y[compIdx] / dy);
                }
            }
            alpha = std::min(alpha, maxNewtonStep / std::abs(step[temperatureIdx]));
            if (!(alpha > stalledStep)) {
                // A step damped to nothing leaves the iterate where it is, and
                // the next step would be the same.
                return std::nullopt;
            }
            for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
                if (absent(compIdx)) {
                    continue;
                }
                x[compIdx] -= alpha * step[compIdx];
                y[compIdx] -= alpha * step[numComponents + compIdx];
            }
            L -= alpha * step[liquidFractionIdx];
            T -= alpha * step[temperatureIdx];
        }
        return std::nullopt;
    }

    /*!
     * \brief A bracket of the root of r(T) on [tLo, tHi].
     *
     * Both ends are evaluated. With both evaluated, they are the bracket if
     * their residuals differ in sign or one is zero; otherwise hSpec is not
     * attained on the interval. Where one end cannot be evaluated, the search
     * starts from the other (bracketToward). Where neither can, a few interior
     * temperatures are tried for a start, and the search goes from there
     * toward the end the residual points to (H increases with T), then toward
     * the other.
     *
     * \param evaluate returns r(T), or nothing where r cannot be evaluated
     * \return the bracket, or nothing
     */
    template <class Evaluate>
    static std::optional<Bracket> findBracket(const Evaluate& evaluate,
                                              const Scalar tLo,
                                              const Scalar tHi,
                                              const Config& cfg,
                                              const int verbosity)
    {
        const auto rLo = evaluate(tLo);
        const auto rHi = evaluate(tHi);
        if (rLo && rHi) {
            if ((*rLo < 0.0) == (*rHi < 0.0) && *rLo != 0.0 && *rHi != 0.0) {
                return std::nullopt; // hSpec is not attained on the interval
            }
            return Bracket{Trial{tLo, *rLo}, Trial{tHi, *rHi}};
        }
        if (rLo) {
            return bracketToward(evaluate, Trial{tLo, *rLo}, tHi, cfg, verbosity);
        }
        if (rHi) {
            return bracketToward(evaluate, Trial{tHi, *rHi}, tLo, cfg, verbosity);
        }

        constexpr std::array<Scalar, 7> probes{0.5, 0.25, 0.75, 0.125, 0.375, 0.625, 0.875};
        for (const Scalar frac : probes) {
            const Scalar c = tLo + frac * (tHi - tLo);
            if (const auto rc = evaluate(c)) {
                const Trial start{c, *rc};
                const Scalar first = *rc > 0.0 ? tLo : tHi;
                const Scalar second = *rc > 0.0 ? tHi : tLo;
                if (auto bracket = bracketToward(evaluate, start, first, cfg, verbosity)) {
                    return bracket;
                }
                return bracketToward(evaluate, start, second, cfg, verbosity);
            }
        }
        return std::nullopt;
    }

    /*!
     * \brief A bracket between the evaluated trial s and the temperature far,
     *        which cannot be evaluated.
     *
     * The temperatures met between s and far that cannot be evaluated are
     * kept; they split the range into gaps. The gap next to s is bisected: an
     * evaluated midpoint with a zero residual or one of the other sign closes
     * the bracket, one of the same sign becomes s, and one that cannot be
     * evaluated is kept. Once that gap is within cfg.temperatureTolerance, s
     * is accepted as a root on the boundary if the secant through the last
     * two evaluated temperatures places the root within that tolerance of it.
     * Otherwise the gaps beyond the temperatures that could not be evaluated
     * are tried at their midpoints, widest first: a temperature there can
     * still be evaluated and close a bracket. The search gives up when every
     * gap is within the tolerance, or after maxBoundarySteps evaluations. A
     * root inside a range that cannot be evaluated is not found.
     *
     * \return the bracket, or nothing
     */
    template <class Evaluate>
    static std::optional<Bracket> bracketToward(const Evaluate& evaluate,
                                                Trial s,
                                                const Scalar far,
                                                const Config& cfg,
                                                const int verbosity)
    {
        if (s.residual == 0.0) {
            return Bracket{s, s};
        }

        // Temperatures that cannot be evaluated, ordered from s toward far.
        const Scalar direction = far > s.temperature ? 1.0 : -1.0;
        auto beyond = [direction](const Scalar x, const Scalar y) {
            return direction * (y - x) > 0.0;
        };
        std::vector<Scalar> failed{far};

        Trial previous = s;
        for (int step = 0; step < maxBoundarySteps; ++step) {
            Scalar m = Scalar(0.5) * (s.temperature + failed.front());
            const bool nearGapOpen = std::abs(failed.front() - s.temperature) > cfg.temperatureTolerance
                                     && m != s.temperature && m != failed.front();
            if (!nearGapOpen) {
                if (previous.temperature != s.temperature && previous.residual != s.residual
                    && std::abs(s.residual * (s.temperature - previous.temperature)
                                / (s.residual - previous.residual)) <= cfg.temperatureTolerance)
                {
                    return Bracket{s, s};
                }
                // The widest gap beyond the first temperature that cannot be
                // evaluated.
                std::size_t widest = failed.size();
                Scalar width = cfg.temperatureTolerance;
                for (std::size_t i = 0; i + 1 < failed.size(); ++i) {
                    const Scalar w = std::abs(failed[i + 1] - failed[i]);
                    const Scalar mid = Scalar(0.5) * (failed[i] + failed[i + 1]);
                    if (w > width && mid != failed[i] && mid != failed[i + 1]) {
                        widest = i;
                        width = w;
                    }
                }
                if (widest == failed.size()) {
                    return std::nullopt;
                }
                m = Scalar(0.5) * (failed[widest] + failed[widest + 1]);
            }

            const auto rm = evaluate(m);
            if (!rm) {
                failed.insert(std::upper_bound(failed.begin(), failed.end(), m,
                                               [&beyond](const Scalar x, const Scalar y) {
                                                   return beyond(x, y);
                                               }),
                              m);
                continue;
            }
            const Trial trial{m, *rm};
            if (trial.residual == 0.0 || (trial.residual < 0.0) != (s.residual < 0.0)) {
                if (verbosity >= 1) {
                    OpmLog::debug(fmt::format("PHFlash: bracket [{}, {}] K found next to "
                                              "{} K, where the enthalpy cannot be evaluated",
                                              std::min(s.temperature, m),
                                              std::max(s.temperature, m),
                                              failed.front()));
                }
                return s.temperature < m ? Bracket{s, trial} : Bracket{trial, s};
            }
            // Same sign: the root lies beyond m. The temperatures between s
            // and m that cannot be evaluated are behind the search now.
            failed.erase(failed.begin(),
                         std::find_if(failed.begin(), failed.end(),
                                      [&](const Scalar f) { return beyond(m, f); }));
            previous = s;
            s = trial;
        }
        return std::nullopt;
    }

    /*!
     * \brief Illinois false position on a bracket, to cfg.temperatureTolerance.
     *
     * A trial that cannot be evaluated is replaced by up to three other
     * temperatures in the bracket; the bracket is only ever updated with an
     * evaluated temperature and its own residual. Where the replacements cannot
     * be evaluated either, the root can still lie next to them: bracketToward()
     * searches from the lower end toward the failed trial, then from the upper
     * end, and the iteration goes on from the bracket it finds. Without one, or
     * after cfg.maxIterations, the search fails.
     *
     * \return the temperature of the root, or nothing
     */
    template <class Evaluate>
    static std::optional<Scalar> illinois(const Evaluate& evaluate,
                                          Bracket bracket,
                                          const Config& cfg,
                                          const int verbosity)
    {
        Trial& a = bracket.lo;
        Trial& b = bracket.hi;

        // The Illinois rule halves the weight of an end kept twice in a row.
        // The residuals stay as evaluated: bracketToward() reads them.
        Scalar weightA = 1.0;
        Scalar weightB = 1.0;
        int retained = 0; // -1: a was replaced last, +1: b was replaced last
        for (int iteration = 0; iteration < cfg.maxIterations; ++iteration) {
            if (a.residual == 0.0) {
                return a.temperature;
            }
            if (b.residual == 0.0) {
                return b.temperature;
            }
            const Scalar mid = Scalar(0.5) * (a.temperature + b.temperature);
            if (b.temperature - a.temperature <= cfg.temperatureTolerance
                || mid == a.temperature || mid == b.temperature)
            {
                return mid; // or the bracket cannot shrink in Scalar
            }
            const Scalar ra = weightA * a.residual;
            const Scalar rb = weightB * b.residual;
            Scalar t = (a.temperature * rb - b.temperature * ra) / (rb - ra);
            if (!(t > a.temperature && t < b.temperature)) {
                t = mid;
            }

            auto rt = evaluate(t);
            if (!rt) {
                for (const Scalar frac : {Scalar(0.5), Scalar(0.25), Scalar(0.75)}) {
                    const Scalar alternative = a.temperature + frac * (b.temperature - a.temperature);
                    if (std::abs(alternative - t) <= cfg.temperatureTolerance) {
                        continue;
                    }
                    rt = evaluate(alternative);
                    if (rt) {
                        t = alternative;
                        break;
                    }
                }
                if (!rt) {
                    auto narrowed = bracketToward(evaluate, a, t, cfg, verbosity);
                    if (!narrowed) {
                        narrowed = bracketToward(evaluate, b, t, cfg, verbosity);
                    }
                    if (!narrowed) {
                        return std::nullopt;
                    }
                    bracket = *narrowed;
                    weightA = 1.0;
                    weightB = 1.0;
                    retained = 0;
                    continue;
                }
            }

            if (*rt == 0.0) {
                return t;
            }
            if ((*rt < 0.0) == (a.residual < 0.0)) {
                a = Trial{t, *rt};
                weightA = 1.0;
                if (retained == -1) {
                    weightB *= Scalar(0.5); // b kept twice in a row
                }
                retained = -1;
            }
            else {
                b = Trial{t, *rt};
                weightB = 1.0;
                if (retained == +1) {
                    weightA *= Scalar(0.5); // a kept twice in a row
                }
                retained = +1;
            }
        }
        return std::nullopt;
    }
};

} // namespace Opm

#endif // OPM_PH_FLASH_HPP
