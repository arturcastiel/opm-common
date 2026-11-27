// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
/*
  Copyright 2022 NORCE.
  Copyright 2022 SINTEF Digital, Mathematics and Cybernetics.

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
 * \copydoc Opm::PTFlash
 */
#ifndef OPM_PT_FLASH_HPP
#define OPM_PT_FLASH_HPP

#include <opm/material/constraintsolvers/FlashStatistics.hpp>
#include <opm/material/constraintsolvers/PTFlashMethod.hpp>
#include <opm/material/constraintsolvers/RachfordRice.hpp>
#include <opm/material/fluidmatrixinteractions/NullMaterial.hpp>
#include <opm/material/fluidmatrixinteractions/MaterialTraits.hpp>
#include <opm/material/fluidstates/CompositionalFluidState.hpp>
#include <opm/material/densead/Evaluation.hpp>
#include <opm/material/densead/Math.hpp>
#include <opm/material/common/MathToolbox.hpp>
#include <opm/material/common/Valgrind.hpp>
#include <opm/material/Constants.hpp>
#include <opm/material/eos/CubicEOS.hpp>

#include <opm/common/ErrorMacros.hpp>
#include <opm/common/Exceptions.hpp>
#include <opm/common/OpmLog/OpmLog.hpp>

#include <dune/common/fvector.hh>
#include <dune/common/fmatrix.hh>
#include <dune/common/classname.hh>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numeric>
#include <optional>
#include <stdexcept>
#include <string>
#include <type_traits>

#include <fmt/format.h>
#include <fmt/ranges.h>

namespace Opm {

/*!
 * \brief Determines the phase compositions, pressures and saturations
 *        given the total mass of all components for the chiwoms problem.
 *
 */
template <class Scalar, class FluidSystem, bool isThermal = false>
class PTFlash
{
    static constexpr int numPhases = FluidSystem::numPhases;
    static constexpr int numComponents = FluidSystem::numComponents;
    enum { oilPhaseIdx = FluidSystem::oilPhaseIdx};
    enum { gasPhaseIdx = FluidSystem::gasPhaseIdx};
    enum { waterPhaseIdx = FluidSystem::waterPhaseIdx};
    static constexpr int numMiscibleComponents = FluidSystem::numMiscibleComponents;
    static constexpr int numMisciblePhases = FluidSystem::numMisciblePhases; //oil, gas
    static constexpr int numEq = numMisciblePhases + numMisciblePhases * numMiscibleComponents;


    // Tangent-plane distance below which a trial phase does not split off.
    // Close to a critical point an unstable feed lowers it by as little as
    // 1e-7 well inside the two-phase region.
    static constexpr Scalar stabilityTolerance = 1e-8;
    // Successive substitution has converged, or has collapsed onto the
    // trivial solution with all equilibrium ratios at one.
    static constexpr Scalar substitutionTolerance = 1e-10;
    static constexpr Scalar trivialSolutionTolerance = 1e-5;
    // Plain substitution steps of a stability trial between two
    // extrapolations, and the largest change of a ln K that one extrapolation
    // may make, see checkStability_().
    static constexpr int stabilityAccelerationInterval = 5;
    static constexpr Scalar maxStabilityExtrapolation = 1.0;
    // A trial whose plain steps stop shrinking while they are this small
    // passes a near-stationary point, and is extrapolated forward along its
    // step: first by stabilityEscapeFactor steps, then by
    // stabilityEscapeGrowth times as many after each one that lowers tm,
    // see checkStability_(). So is one whose steps shrink by less than
    // stabilityEscapeContraction per step, or do not shrink, of any size,
    // after an extrapolation of the remaining steps overshot.
    static constexpr Scalar maxStabilityEscapeStep = 1e-3;
    static constexpr Scalar stabilityEscapeContraction = 0.01;
    static constexpr Scalar stabilityEscapeFactor = 8;
    static constexpr Scalar stabilityEscapeGrowth = 8;
    static constexpr Scalar maxStabilityEscapeFactor = 1e6;
    // Substitution steps of a stability trial before second-order steps take
    // over, and the largest change of a ln W that one such step may make,
    // see stabilityNewtonStep_().
    static constexpr int stabilityNewtonStart = 3;
    static constexpr Scalar maxStabilityNewtonStep = 1.0;
    // Substitution steps a cold start takes on the split before the
    // stability test, see flashFirst_(): without a phase below the tangent
    // plane of the feed, and in all.
    static constexpr int flashFirstIterations = 2;
    static constexpr int flashFirstMaxIterations = 3;
    // The clamps of CubicEOS::computeFugacityCoefficient(); a clamped value
    // does not give a tangent-plane distance.
    static constexpr Scalar maxFugacityCoefficient = 1e10;
    static constexpr Scalar minFugacityCoefficient = 1e-10;
    // The shifts of the modified Cholesky factorisation of
    // gibbsNewtonComposition_(), relative to the ideal-mixture diagonal of
    // the Hessian: none, then firstHessianShift times powers of ten.
    static constexpr Scalar firstHessianShift = 1e-4;
    static constexpr int maxHessianShifts = 8;
    // The hand-over from successive substitution to Newton in the hybrid
    // method. Substitution continues while its observed convergence rate
    // predicts convergence within maxPredictedSubstitutionSteps more steps,
    // up to maxHybridSubstitutionSteps: a substitution step costs a fraction
    // of a Newton step. Otherwise Newton takes over after
    // substitutionStepsBeforeNewton steps.
    static constexpr int substitutionStepsBeforeNewton = 5;
    static constexpr int maxHybridSubstitutionSteps = 20;
    static constexpr Scalar maxPredictedSubstitutionSteps = 8;
    // Newton on the two-phase split that has not halved its residual for
    // newtonMaxStepsWithoutProgress steps is not converging to the root it
    // started near: it wanders, or stalls on a local minimum of the residual
    // norm where the Jacobian is nearly singular, and would only stop at the
    // iteration limit. Converging Newton halves the residual every step.
    static constexpr unsigned newtonMaxStepsWithoutProgress = 10;
    static constexpr Scalar newtonProgressFactor = 0.5;
    // Plain substitution steps of the two-phase split between two
    // extrapolations, see successiveSubstitutionComposition_().
    static constexpr int substitutionAccelerationInterval = 5;

public:
    /*!
     * \brief Calculates the fluid state from the global mole fractions of the components and the phase pressures
     *
     */
    template <class FluidState>
    static bool solve(FluidState& fluid_state,
                      PTFlashMethod twoPhaseMethod,
                      Scalar flash_tolerance,
                      const unsigned eosRegionIdx,
                      int verbosity = 0)
    {
        using ScalarFluidState = CompositionalFluidState<Scalar, FluidSystem>;
        // Solve on a value-only copy; derivatives are reconstructed on the
        // caller's state after the scalar flash has converged.
        ScalarFluidState scalar_state;

        for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
            scalar_state.setKvalue(compIdx, Opm::getValue(fluid_state.K(compIdx)));
            scalar_state.setMoleFraction(compIdx, Opm::getValue(fluid_state.moleFraction(compIdx)));
        }

        scalar_state.setLvalue(Opm::getValue(fluid_state.L()));
        scalar_state.setPressure(FluidSystem::oilPhaseIdx,
                                 Opm::getValue(fluid_state.pressure(FluidSystem::oilPhaseIdx)));
        scalar_state.setPressure(FluidSystem::gasPhaseIdx,
                                 Opm::getValue(fluid_state.pressure(FluidSystem::gasPhaseIdx)));

        scalar_state.setTemperature(Opm::getValue(fluid_state.temperature(0)));

        const auto [is_single_phase, newton_jacobian]
            = flashScalar_(scalar_state, twoPhaseMethod, flash_tolerance, eosRegionIdx, verbosity);

        // Transfer the converged values before reconstructing their derivatives.
        for (int compIdx=0; compIdx<numComponents; ++compIdx){
            const auto liquid_mole_fraction = scalar_state.moleFraction(oilPhaseIdx, compIdx);
            fluid_state.setMoleFraction(oilPhaseIdx, compIdx, liquid_mole_fraction);
            const auto vapour_mole_fraction = scalar_state.moleFraction(gasPhaseIdx, compIdx);
            fluid_state.setMoleFraction(gasPhaseIdx, compIdx, vapour_mole_fraction);
            // Callers warm-start the next flash from these, see flashScalar_().
            if (!is_single_phase) {
                fluid_state.setKvalue(compIdx, scalar_state.K(compIdx));
            }
        }

        updateDerivatives_(scalar_state, fluid_state, eosRegionIdx, is_single_phase,
                           newton_jacobian);

        return is_single_phase;
    } //end solve

    /*!
     * \brief Calculates the chemical equilibrium from the component
     *        fugacities in a phase.
     *
     * This is a convenience method which assumes that the capillary pressure is
     * zero...
     */
    template <class FluidState, class ComponentVector>
    static void solve(FluidState& fluid_state,
                      const ComponentVector& globalMolarities,
                      Scalar tolerance = 0.0)
    {
        using MaterialTraits = NullMaterialTraits<Scalar, numPhases>;
        using MaterialLaw = NullMaterial<MaterialTraits>;
        using MaterialLawParams = typename MaterialLaw::Params;

        MaterialLawParams matParams;
        solve<MaterialLaw>(fluid_state, matParams, globalMolarities, tolerance);
    }

    /*!
     * \brief The isothermal flash on a scalar fluid state, without derivatives.
     *
     * The stages are:
     * -# for a cold start not labelled single-phase (\f$L\f$ outside
     *    \f$[0, 1]\f$), a few substitution steps of the split from the
     *    incoming ratios, see flashFirst_(); a split below the Gibbs energy
     *    of the feed proves it unstable, is finished and skips the stages up
     *    to the last;
     * -# a stability test when the state does not already carry a two-phase
     *    split (\f$L \le 0\f$ or \f$L \ge 1\f$), which either declares the
     *    mixture single-phase or returns starting equilibrium ratios; each
     *    trial phase is evaluated at the pressure of the phase it is tested against;
     * -# for a two-phase mixture, the Rachford-Rice equation for the
     *    starting liquid fraction, then the phase compositions from
     *    equality of fugacities by successive substitution and/or Newton;
     * -# a split whose gas phase has the higher Li pseudo-critical temperature
     *    is relabelled, and solved again when the phase pressures differ;
     * -# a finite negative-flash liquid fraction, or substitution that ends at
     *    a Rachford-Rice endpoint, is labelled single-phase: liquid for
     *    \f$L \ge 1\f$ and vapour for \f$L \le 0\f$;
     * -# a rejected split, or coincident phases from a warm start, triggers a
     *    new stability test from Wilson estimates and at most one retry; and
     * -# for a mixture the stability test finds single-phase, Li's phase label.
     *
     * The state also receives the fugacity coefficients of the phase
     * compositions it returns, which are the feed for a single phase.
     *
     * \return Whether the mixture is single-phase.
     */
    template <typename FluidState>
    static bool flash_solve_scalar(FluidState& fluid_state,
                                   PTFlashMethod twoPhaseMethod,
                                   const Scalar flash_tolerance,
                                   const unsigned eosRegionIdx,
                                   const int verbosity = 0)
    {
        const bool is_single_phase
            = flashScalar_(fluid_state, twoPhaseMethod, flash_tolerance, eosRegionIdx, verbosity)
                  .single_phase;
        // The solve leaves those of its last evaluation, which need not be the result.
        using ParamCache =
            typename FluidSystem::template ParameterCache<typename FluidState::ValueType>;
        ParamCache param_cache(eosRegionIdx);
        for (unsigned phaseIdx = 0; phaseIdx < numMisciblePhases; ++phaseIdx) {
            param_cache.updatePhase(fluid_state, phaseIdx);
            for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
                fluid_state.setFugacityCoefficient(
                    phaseIdx,
                    compIdx,
                    FluidSystem::fugacityCoefficient(fluid_state, param_cache, phaseIdx, compIdx));
            }
        }
        return is_single_phase;
    }

protected:
    static constexpr std::size_t numFlashUnknowns = numMisciblePhases * numMiscibleComponents + 1;
    // x, y and L, then both phase pressures and the temperature.
    using JacobianState = std::array<Scalar, numFlashUnknowns + 3>;

    //! The composition Jacobian dF/d(x, y, L) where newtonComposition_()
    //! converged, and the state it was assembled at.
    struct NewtonJacobian
    {
        Dune::FieldMatrix<Scalar, numFlashUnknowns, numFlashUnknowns> jacobian;
        JacobianState state;
    };

    //! The fugacity coefficients of one composition on the cubic roots of
    //! the oil and of the gas phase, as the equation of state gives them.
    using RootCoefficients = std::array<Dune::FieldVector<Scalar, numComponents>, numMisciblePhases>;

    //! A scalar flash result, with the composition Jacobian when Newton
    //! finished the split.
    struct ScalarFlashResult
    {
        bool single_phase;
        std::optional<NewtonJacobian> newton_jacobian;
    };

    //! flash_solve_scalar(), also returning the composition Jacobian when
    //! Newton finished the split.
    template <typename FluidState>
    static ScalarFlashResult flashScalar_(FluidState& fluid_state,
                                          PTFlashMethod twoPhaseMethod,
                                          const Scalar flash_tolerance,
                                          const unsigned eosRegionIdx,
                                          const int verbosity)
    {
        std::optional<NewtonJacobian> newton_jacobian;
        // States without a physical two-phase fraction require stability
        // analysis. Every completed split is classified below.
        bool is_single_phase = false;
        bool is_negative_flash = false;
        auto L_scalar = fluid_state.L();
        using ScalarVector = Dune::FieldVector<Scalar, numComponents>;
        ScalarVector K_scalar, z_scalar;
        for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
            K_scalar[compIdx] = fluid_state.K(compIdx);
            z_scalar[compIdx] = fluid_state.moleFraction(compIdx);
        }

        // Here, a cold start means there is no usable previous two-phase split
        // (L is outside (0, 1)); a warm start reuses previous K and L values.
        const bool is_cold_start = L_scalar <= 0 || L_scalar >= 1;
        // A cold start first tries the split itself; one that lowers the
        // Gibbs energy below the feed's makes the stability test unnecessary.
        // It leaves the feed on both cubic roots for the stability test.
        std::optional<RootCoefficients> feed_coefficients;
        const bool split_from_flash_first = is_cold_start
            && flashFirst_(K_scalar, L_scalar, newton_jacobian, fluid_state, z_scalar,
                           twoPhaseMethod, flash_tolerance, eosRegionIdx, verbosity,
                           feed_coefficients);
        const RootCoefficients* feed_on_roots
            = feed_coefficients ? &*feed_coefficients : nullptr;
        if (is_cold_start && !split_from_flash_first) {
            if (verbosity >= 1) {
                OpmLog::debug("Perform stability test (L <= 0 or L >= 1)!");
            }
            phaseStabilityTest_(is_single_phase, K_scalar, fluid_state, z_scalar, eosRegionIdx,
                                verbosity, feed_on_roots);
        }
        if (verbosity >= 1) {
            OpmLog::debug(fmt::format("Inputs after stability test are K = [{}], L = [{}], z = [{}], P = {}, and T = {}",
                                     fmt::join(K_scalar, " "), L_scalar, fmt::join(z_scalar, " "),
                                     fluid_state.pressure(0), fluid_state.temperature(0)));
        }
        // Update the composition if cell is two-phase
        if (!is_single_phase && !split_from_flash_first) {
            const auto try_solve_split = [&](const auto& on_failure) {
                newton_jacobian.reset();
                try {
                    OPM_FLASH_COUNT(rachfordRiceSolves);
                    L_scalar = RachfordRice::solve(K_scalar, z_scalar, verbosity);
                    newton_jacobian = flash_2ph(z_scalar, twoPhaseMethod, K_scalar, L_scalar,
                                                fluid_state, flash_tolerance, eosRegionIdx,
                                                verbosity);
                    keepHeavierPhaseInOilSlot_(z_scalar,
                                               twoPhaseMethod,
                                               K_scalar,
                                               L_scalar,
                                               fluid_state,
                                               flash_tolerance,
                                               eosRegionIdx,
                                               verbosity,
                                               newton_jacobian);
                    return true;
                }
                catch (const NumericalProblem& error) {
                    on_failure(error);
                }
                catch (const Dune::FMatrixError& error) {
                    on_failure(error);
                }
                return false;
            };
            const auto classify_negative_flash = [&]() {
                const Scalar liquid_fraction = Opm::getValue(L_scalar);
                is_negative_flash = liquid_fraction <= 0. || liquid_fraction >= 1.;
                is_single_phase = is_negative_flash;
                if (is_negative_flash) {
                    L_scalar = liquid_fraction <= 0. ? 0. : 1.;
                }
            };

            // Rachford Rice equation to get initial L for composition solver
            const bool split_succeeded = try_solve_split([&](const auto& error) {
                if (verbosity >= 1) {
                    OpmLog::debug(fmt::format(
                        "The two-phase flash was rejected ({}); reassessing phase stability.",
                        error.what()));
                }
            });

            // Substitution ends exactly at L = 0 or 1 when it collapses the trial
            // phase. Take this before the classification below clamps L.
            const bool at_endpoint = split_succeeded && (L_scalar == 0 || L_scalar == 1);

            // A finite negative-flash root outside [0, 1] is the single-phase
            // criterion, not a failed composition solve.
            if (split_succeeded) {
                classify_negative_flash();
            }

            const bool phases_coincide = split_succeeded && phasesCoincide_(fluid_state);
            // A cold start follows an instability result; coincident phases
            // contradict it unless the split ended at an exact endpoint.
            if (phases_coincide && is_cold_start && !at_endpoint) {
                OPM_THROW_NOLOG(NumericalProblem,
                                "The two-phase flash converged to coincident phases after "
                                "stability analysis identified an unstable mixture");
            }
            // A warm start must be reassessed from Wilson estimates because its
            // stored K may be a trivial fixed point.
            if (!split_succeeded || (phases_coincide && !is_cold_start)) {
                // A coincident trial has no phase direction to preserve.
                is_negative_flash = false;
                if (phases_coincide && verbosity >= 1) {
                    OpmLog::debug("The two-phase flash converged to coincident phases; "
                                  "reassessing phase stability.");
                }

                // A uniform K vector also represents coincident normalised
                // compositions and can be a trivial fixed point of the
                // stability trials. Restart from Wilson estimates to obtain an
                // independent test.
                for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
                    K_scalar[compIdx] = fluid_state.wilsonK_(compIdx, eosRegionIdx);
                }
                phaseStabilityTest_(is_single_phase, K_scalar, fluid_state, z_scalar,
                                    eosRegionIdx, verbosity, feed_on_roots);
                if (!is_single_phase) {
                    OPM_FLASH_COUNT(splitRetries);
                    // Stability found a distinct trial phase and returned a
                    // fresh K estimate. Retry the split once from that state.
                    try_solve_split([](const auto& error) {
                        OPM_THROW_NOLOG(
                            NumericalProblem,
                            fmt::format("Two-phase flash retry failed after stability "
                                        "analysis: {}",
                                        error.what()));
                    });
                    const bool retry_at_endpoint = L_scalar == 0 || L_scalar == 1;
                    classify_negative_flash();
                    if (!retry_at_endpoint && phasesCoincide_(fluid_state)) {
                        OPM_THROW_NOLOG(NumericalProblem,
                                        "The two-phase flash retry converged to coincident phases "
                                        "after stability analysis identified an unstable mixture");
                    }
                }
            }
        }
        if (is_single_phase) {
            newton_jacobian.reset();
            for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
                fluid_state.setMoleFraction(gasPhaseIdx, compIdx, z_scalar[compIdx]);
                fluid_state.setMoleFraction(oilPhaseIdx, compIdx, z_scalar[compIdx]);
            }
            if (!is_negative_flash) {
                // Cell is one-phase. Use Li's phase labeling method to see if it's liquid or vapor
                L_scalar = li_single_phase_label_(fluid_state, z_scalar, eosRegionIdx, verbosity);
            }
        } else {
            // The converged ratios seed the next warm start. A single-phase
            // result keeps the incoming ones: ratios near one would start the
            // next stability test at its trivial solution.
            for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
                const auto liquid_mole_fraction = fluid_state.moleFraction(oilPhaseIdx, compIdx);
                if (liquid_mole_fraction > 0) {
                    fluid_state.setKvalue(compIdx,
                                          fluid_state.moleFraction(gasPhaseIdx, compIdx)
                                              / liquid_mole_fraction);
                }
            }
        }
        fluid_state.setLvalue(L_scalar);
        return {is_single_phase, newton_jacobian};
    }

    //! \brief Li's pseudo-critical temperature, the critical temperatures
    //!        weighted by the critical volume each component contributes.
    template <class Composition>
    static Scalar liPseudoCriticalTemperature_(const unsigned eosRegionIdx,
                                               const Composition& composition)
    {
        Scalar volume = 0;
        Scalar weightedTemperature = 0;
        for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
            const Scalar share = FluidSystem::criticalVolume(compIdx, eosRegionIdx)
                * Opm::getValue(composition(compIdx));
            volume += share;
            weightedTemperature += share * FluidSystem::criticalTemperature(compIdx, eosRegionIdx);
        }
        return weightedTemperature / volume;
    }

    /*!
     * \brief Put the liquid-like phase of a two-phase split in the oil slot.
     *
     * Substitution from ratios near one can converge to the split with its
     * phases in the opposite slots. The liquid-like phase is the one with the
     * higher Li pseudo-critical temperature, which also labels single phases.
     * With unequal phase pressures the swapped phases were in equilibrium at
     * each other's pressure, so the split is solved again from them.
     * \p newton_jacobian is cleared when the phases are swapped and replaced by
     * the Jacobian of the solve that follows. Only a two-phase split with
     * distinct phases is relabelled.
     *
     * \throws NumericalProblem when the split solved again is not two-phase
     *         with the liquid-like phase in the oil slot, so the caller can
     *         reassess phase stability.
     */
    template <class FlashFluidState, class ComponentVector>
    static void keepHeavierPhaseInOilSlot_(const ComponentVector& z,
                                           PTFlashMethod method,
                                           ComponentVector& K,
                                           typename FlashFluidState::ValueType& L,
                                           FlashFluidState& fluid_state,
                                           const Scalar flash_tolerance,
                                           const unsigned eosRegionIdx,
                                           int verbosity,
                                           std::optional<NewtonJacobian>& newton_jacobian)
    {
        const auto phaseTemperature = [&fluid_state, eosRegionIdx](int phaseIdx) {
            return liPseudoCriticalTemperature_(
                eosRegionIdx, [&fluid_state, phaseIdx](int compIdx) {
                    return fluid_state.moleFraction(phaseIdx, compIdx);
                });
        };
        const auto phasesSwapped = [&phaseTemperature] {
            return phaseTemperature(gasPhaseIdx) > phaseTemperature(oilPhaseIdx);
        };
        if (!(L > 0 && L < 1) || phasesCoincide_(fluid_state) || !phasesSwapped()) {
            return;
        }
        for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
            const auto liquid_mole_fraction = fluid_state.moleFraction(gasPhaseIdx, compIdx);
            fluid_state.setMoleFraction(
                gasPhaseIdx, compIdx, fluid_state.moleFraction(oilPhaseIdx, compIdx));
            fluid_state.setMoleFraction(oilPhaseIdx, compIdx, liquid_mole_fraction);
        }
        L = 1 - L;
        newton_jacobian.reset();
        for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
            const auto liquid_mole_fraction = fluid_state.moleFraction(oilPhaseIdx, compIdx);
            K[compIdx] = liquid_mole_fraction > 0
                ? fluid_state.moleFraction(gasPhaseIdx, compIdx) / liquid_mole_fraction
                : 1.0;
            fluid_state.setKvalue(compIdx, K[compIdx]);
        }
        if (verbosity >= 1) {
            OpmLog::debug(fmt::format("The split converged with its phases swapped; relabelled "
                                      "it to L = {}",
                                      L));
        }
        if (fluid_state.pressure(oilPhaseIdx) == fluid_state.pressure(gasPhaseIdx)) {
            return;
        }
        newton_jacobian = flash_2ph(z, method, K, L, fluid_state, flash_tolerance, eosRegionIdx,
                                    verbosity);
        // Newton can return to the swapped split; swapping again would not end.
        if (!(L > 0 && L < 1) || phasesCoincide_(fluid_state) || phasesSwapped()) {
            OPM_THROW_NOLOG(NumericalProblem,
                            "The relabelled split did not stay two-phase with the liquid-like "
                            "phase as oil when solved again at the phase pressures");
        }
    }

    template <class Vector, class FlashFluidState>
    static typename Vector::field_type li_single_phase_label_(const FlashFluidState& fluid_state, const Vector& z, const unsigned eosRegionIdx, int verbosity)
    {
        const auto Tc_est
            = liPseudoCriticalTemperature_(eosRegionIdx, [&z](int compIdx) { return z[compIdx]; });

        // Get temperature
        const auto& T = fluid_state.temperature(0);

        // If temperature is below estimated critical temperature --> phase = liquid; else vapor
        typename Vector::field_type L;
        if (T < Tc_est) {
            // Liquid
            L = 1.0;

            // Print
            if (verbosity >= 1) {
                OpmLog::debug(fmt::format("Cell is single-phase, liquid (L = 1.0) due to Li's phase labeling method giving T < Tc_est ({} < {})!",
                                         T, Tc_est));
            }
        }
        else {
            // Vapor
            L = 0.0;

            // Print
            if (verbosity >= 1) {
                OpmLog::debug(fmt::format("Cell is single-phase, vapor (L = 0.0) due to Li's phase labeling method giving T >= Tc_est ({} >= {})!",
                                         T, Tc_est));
            }
        }

        return L;
    }

    /*!
     * \brief The tangent plane of the Gibbs energy at the feed,
     *        \f$d_i = \ln z_i + \ln\varphi_i(\mathbf z)\f$, on the stable cubic
     *        root of the feed (the lower \f$\sum_i z_i d_i\f$).
     *
     * The coefficients are those of the equation of state, as the stability
     * trials use them. A volume translation adds the same term to the plane
     * and to every phase measured against it, see flashFirst_(), so it does
     * not change a tangent-plane distance.
     *
     * \param[out] stable_phase_idx If given, the phase whose root is the stable one.
     * \param[out] coefficients If given, the coefficients of the feed on both
     *             roots, 1 for an absent component.
     * \return nothing where a fugacity coefficient is at its clamp
     */
    template <class FlashFluidState, class ComponentVector, class ParamCache>
    static std::optional<Dune::FieldVector<Scalar, numComponents>>
    feedTangentPlane_(const FlashFluidState& fluid_state,
                      const ComponentVector& z,
                      ParamCache& param_cache,
                      int* stable_phase_idx = nullptr,
                      RootCoefficients* coefficients = nullptr)
    {
        using CubicEOS = typename Opm::CubicEOS<Scalar, FluidSystem>;
        using PlaneVector = Dune::FieldVector<Scalar, numComponents>;
        FlashFluidState feed_state = fluid_state;
        for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
            feed_state.setMoleFraction(oilPhaseIdx, compIdx, z[compIdx]);
            feed_state.setMoleFraction(gasPhaseIdx, compIdx, z[compIdx]);
        }
        std::optional<PlaneVector> plane;
        Scalar plane_gibbs = 0.0;
        for (unsigned phaseIdx = 0; phaseIdx < numMisciblePhases; ++phaseIdx) {
            param_cache.updatePhase(feed_state, phaseIdx);
            PlaneVector phase_plane(0.0);
            Scalar phase_gibbs = 0.0;
            for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
                const Scalar z_i = Opm::getValue(z[compIdx]);
                if (!(z_i > 0.)) {
                    if (coefficients != nullptr) {
                        (*coefficients)[phaseIdx][compIdx] = 1.;
                    }
                    continue;
                }
                const Scalar phi = Opm::getValue(
                    CubicEOS::computeFugacityCoefficient(feed_state, param_cache, phaseIdx, compIdx));
                if (!(phi > minFugacityCoefficient && phi < maxFugacityCoefficient)) {
                    return std::nullopt;
                }
                if (coefficients != nullptr) {
                    (*coefficients)[phaseIdx][compIdx] = phi;
                }
                phase_plane[compIdx] = std::log(z_i * phi);
                phase_gibbs += z_i * phase_plane[compIdx];
            }
            if (!plane || phase_gibbs < plane_gibbs) {
                plane = phase_plane;
                plane_gibbs = phase_gibbs;
                if (stable_phase_idx != nullptr) {
                    *stable_phase_idx = static_cast<int>(phaseIdx);
                }
            }
        }
        return plane;
    }

    /*!
     * \brief Flash first, stability on demand.
     *
     * A cold start without a phase state (the incoming \f$L\f$ is neither 0
     * nor 1) at equal phase pressures first takes substitution steps of the
     * two-phase split from the incoming ratios, the order Michelsen
     * recommends and thermopack (twoPhaseTPflash) and neqsim (TPflash) use.
     * After each step both phases are measured against the tangent plane
     * \f$\mathbf d\f$ of the feed,
     *
     * \f[ \mathrm{tpd}(\mathbf w) = \sum_i w_i \left(\ln w_i + \ln\varphi_i(\mathbf w) - d_i\right). \f]
     *
     * The Gibbs energy of the split exceeds that of the feed by
     * \f$L\,\mathrm{tpd}(\mathbf x) + (1 - L)\,\mathrm{tpd}(\mathbf y)\f$.
     * When this is below \f$-\f$stabilityTolerance, a phase lies below the
     * tangent plane: the feed is unstable, which is all the stability test
     * could establish, so the test is skipped and the split, already below
     * the feed, is finished by \p twoPhaseMethod and relabelled as any split.
     *
     * Each step needs an interior Rachford-Rice root and fugacity
     * coefficients off their clamps. After flashFirstIterations steps the
     * attempt continues, up to flashFirstMaxIterations, only while a phase is
     * below the plane. A split whose phase is below the plane but whose
     * Gibbs energy is not yet below the feed is not finished from here:
     * Newton from such a start can take hundreds of steps where the
     * stability test's ratios converge in a few.
     *
     * Without acceptance, or when the finished split is not a distinct
     * interior one, the fluid state is restored and the caller runs the
     * stability test from the incoming ratios, as without this step. An
     * incoming \f$L\f$ of 0 or 1 is a single-phase result of the previous
     * call; such a state is most likely still single-phase and goes to the
     * stability test directly.
     *
     * The phases are measured with the coefficients of the equation of
     * state, as the feed's tangent plane is: a volume translation adds
     * \f$-\sum_i z_i s_i B_i\f$ to the Gibbs energy of every split and of the
     * feed alike, and cancels in the fugacity ratios of the substitution.
     * An evaluation the equation of state rejects ends the attempt.
     *
     * \param[out] feed_coefficients The feed on both cubic roots, where its
     *             tangent plane was evaluated, for the stability test.
     * \return whether the split was accepted; K, L, the fluid state and the
     *         Newton Jacobian then hold it
     */
    template <class FlashFluidState, class ComponentVector>
    static bool flashFirst_(ComponentVector& K,
                            typename FlashFluidState::ValueType& L,
                            std::optional<NewtonJacobian>& newton_jacobian,
                            FlashFluidState& fluid_state,
                            const ComponentVector& z,
                            const PTFlashMethod twoPhaseMethod,
                            const Scalar flash_tolerance,
                            const unsigned eosRegionIdx,
                            const int verbosity,
                            std::optional<RootCoefficients>& feed_coefficients)
    {
        using ValueType = typename FlashFluidState::ValueType;
        using ParamCache = typename FluidSystem::template ParameterCache<ValueType>;
        using CubicEOS = typename Opm::CubicEOS<Scalar, FluidSystem>;

        // The Gibbs energies of the phases compare only at one pressure.
        if (L == 0. || L == 1.
            || fluid_state.pressure(oilPhaseIdx) != fluid_state.pressure(gasPhaseIdx)) {
            return false;
        }
        const FlashFluidState incoming_state = fluid_state;
        ComponentVector trial_K = K;
        for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
            if (!(Opm::getValue(z[compIdx]) > 0.)) {
                trial_K[compIdx] = 1.;
            }
        }
        ValueType trial_L = 0.;
        std::optional<Dune::FieldVector<Scalar, numComponents>> feed_plane;
        bool feed_is_unstable = false;
        ParamCache param_cache(eosRegionIdx);
        for (int iteration = 0; iteration < flashFirstMaxIterations; ++iteration) {
            try {
                OPM_FLASH_COUNT(rachfordRiceSolves);
                trial_L = RachfordRice::solve(trial_K, z, 0);
            }
            catch (const NumericalProblem&) {
                break;
            }
            if (!(trial_L > 0. && trial_L < 1.)) {
                break;
            }
            OPM_FLASH_COUNT(ssiIterations);
            computeLiquidVapor_(fluid_state, trial_L, trial_K, z);
            bool is_clamped = false;
            try {
                for (unsigned phaseIdx = 0; phaseIdx < numMisciblePhases; ++phaseIdx) {
                    param_cache.updatePhase(fluid_state, phaseIdx);
                    for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
                        const auto phi = CubicEOS::computeFugacityCoefficient(
                            fluid_state, param_cache, phaseIdx, compIdx);
                        fluid_state.setFugacityCoefficient(phaseIdx, compIdx, phi);
                        is_clamped = is_clamped
                            || !(Opm::getValue(phi) > minFugacityCoefficient
                                 && Opm::getValue(phi) < maxFugacityCoefficient);
                    }
                }
                if (!is_clamped && !feed_plane) {
                    RootCoefficients coefficients;
                    feed_plane = feedTangentPlane_(incoming_state, z, param_cache, nullptr,
                                                   &coefficients);
                    if (feed_plane) {
                        feed_coefficients = coefficients;
                    }
                }
            }
            catch (const NumericalProblem&) {
                break;
            }
            if (is_clamped || !feed_plane) {
                break;
            }
            const auto tangent_plane_distance = [&](const unsigned phaseIdx) {
                Scalar distance = 0.0;
                for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
                    const Scalar w = Opm::getValue(fluid_state.moleFraction(phaseIdx, compIdx));
                    if (Opm::getValue(z[compIdx]) > 0. && w > 0.) {
                        const Scalar phi
                            = Opm::getValue(fluid_state.fugacityCoefficient(phaseIdx, compIdx));
                        distance += w * (std::log(w * phi) - (*feed_plane)[compIdx]);
                    }
                }
                return distance;
            };
            const Scalar liquid_distance = tangent_plane_distance(oilPhaseIdx);
            const Scalar vapour_distance = tangent_plane_distance(gasPhaseIdx);
            const Scalar liquid_fraction = Opm::getValue(trial_L);
            if (liquid_fraction * liquid_distance + (1. - liquid_fraction) * vapour_distance
                < -stabilityTolerance) {
                feed_is_unstable = true;
                break;
            }
            const bool phase_below_plane = liquid_distance < -stabilityTolerance
                || vapour_distance < -stabilityTolerance;
            if (!phase_below_plane && iteration + 1 >= flashFirstIterations) {
                break;
            }
            for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
                if (Opm::getValue(z[compIdx]) > 0.) {
                    trial_K[compIdx] *= fluid_state.fugacity(oilPhaseIdx, compIdx)
                        / fluid_state.fugacity(gasPhaseIdx, compIdx);
                }
            }
        }

        if (feed_is_unstable) {
            if (verbosity >= 1) {
                OpmLog::debug("A phase of the split below the tangent plane of the feed: "
                              "unstable, no stability test.");
            }
            try {
                auto jacobian = flash_2ph(z, twoPhaseMethod, trial_K, trial_L, fluid_state,
                                          flash_tolerance, eosRegionIdx, verbosity);
                keepHeavierPhaseInOilSlot_(z, twoPhaseMethod, trial_K, trial_L, fluid_state,
                                           flash_tolerance, eosRegionIdx, verbosity, jacobian);
                const Scalar liquid_fraction = Opm::getValue(trial_L);
                if (liquid_fraction > 0. && liquid_fraction < 1.
                    && !phasesCoincide_(fluid_state)) {
                    // Substitution from the incoming ratios reaches a
                    // stationary point below the feed, not necessarily the
                    // stable split: where the liquid is unstable, the split
                    // from the stability test of the feed replaces it if its
                    // Gibbs energy is lower.
                    if (!liquidPhaseIsStable_(fluid_state, incoming_state, eosRegionIdx,
                                              verbosity)) {
                        replaceByLowerSplit_(trial_K, trial_L, jacobian, fluid_state,
                                             incoming_state, z, twoPhaseMethod, flash_tolerance,
                                             eosRegionIdx, verbosity);
                    }
                    K = trial_K;
                    L = trial_L;
                    newton_jacobian = std::move(jacobian);
                    return true;
                }
            }
            catch (const NumericalProblem&) {
            }
            catch (const Dune::FMatrixError&) {
            }
        }
        fluid_state = incoming_state;
        return false;
    }

    /*!
     * \brief The Gibbs energy of a split relative to RT,
     *        \f$\sum_\alpha n_\alpha \sum_i w_{\alpha i} \ln (w_{\alpha i} \varphi_{\alpha i})\f$,
     *        with \f$n\f$ = L for the liquid and 1 - L for the vapour.
     */
    template <class FlashFluidState>
    static Scalar splitGibbsEnergy_(const FlashFluidState& fluid_state,
                                    const Scalar L,
                                    const unsigned eosRegionIdx)
    {
        using ParamCache =
            typename FluidSystem::template ParameterCache<typename FlashFluidState::ValueType>;
        ParamCache param_cache(eosRegionIdx);
        Scalar energy = 0.0;
        for (const unsigned phaseIdx : {static_cast<unsigned>(oilPhaseIdx),
                                        static_cast<unsigned>(gasPhaseIdx)}) {
            param_cache.updatePhase(fluid_state, phaseIdx);
            const Scalar amount = phaseIdx == static_cast<unsigned>(oilPhaseIdx) ? L : 1.0 - L;
            for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
                const Scalar w = Opm::getValue(fluid_state.moleFraction(phaseIdx, compIdx));
                if (w > 0.) {
                    const Scalar phi = Opm::getValue(
                        FluidSystem::fugacityCoefficient(fluid_state, param_cache, phaseIdx, compIdx));
                    energy += amount * w * std::log(w * phi);
                }
            }
        }
        return energy;
    }

    /*!
     * \brief The split from the stability test of the feed in place of a
     *        given one (K, L, the fluid state and the Newton Jacobian) when
     *        its Gibbs energy is lower. The given split is kept when the test
     *        finds the feed stable or its split fails.
     */
    template <class FlashFluidState, class ComponentVector>
    static void replaceByLowerSplit_(ComponentVector& K,
                                     typename FlashFluidState::ValueType& L,
                                     std::optional<NewtonJacobian>& newton_jacobian,
                                     FlashFluidState& fluid_state,
                                     const FlashFluidState& incoming_state,
                                     const ComponentVector& z,
                                     const PTFlashMethod twoPhaseMethod,
                                     const Scalar flash_tolerance,
                                     const unsigned eosRegionIdx,
                                     const int verbosity)
    {
        FlashFluidState other_state = incoming_state;
        ComponentVector other_K;
        for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
            other_K[compIdx] = incoming_state.K(compIdx);
        }
        try {
            bool feed_is_stable = false;
            phaseStabilityTest_(feed_is_stable, other_K, other_state, z, eosRegionIdx, verbosity);
            if (feed_is_stable) {
                return;
            }
            OPM_FLASH_COUNT(rachfordRiceSolves);
            typename FlashFluidState::ValueType other_L = RachfordRice::solve(other_K, z, 0);
            if (!(other_L > 0. && other_L < 1.)) {
                return;
            }
            auto other_jacobian = flash_2ph(z, twoPhaseMethod, other_K, other_L, other_state,
                                            flash_tolerance, eosRegionIdx, verbosity);
            keepHeavierPhaseInOilSlot_(z, twoPhaseMethod, other_K, other_L, other_state,
                                       flash_tolerance, eosRegionIdx, verbosity, other_jacobian);
            const Scalar other_fraction = Opm::getValue(other_L);
            if (!(other_fraction > 0. && other_fraction < 1.) || phasesCoincide_(other_state)) {
                return;
            }
            if (splitGibbsEnergy_(other_state, other_fraction, eosRegionIdx)
                < splitGibbsEnergy_(fluid_state, Opm::getValue(L), eosRegionIdx)
                      - stabilityTolerance) {
                K = other_K;
                L = other_L;
                newton_jacobian = std::move(other_jacobian);
                fluid_state = other_state;
            }
        }
        catch (const NumericalProblem&) {
        }
        catch (const Dune::FMatrixError&) {
        }
    }

    /*!
     * \brief Whether a liquid-like trial phase grown from the liquid of a
     *        converged split, with the ratios of the incoming state, finds
     *        it stable.
     *
     * A split below the Gibbs energy of the feed proves the feed unstable,
     * but the split that substitution reaches from Wilson's ratios is only a
     * stationary point: where the feed can split in more than one way (two
     * liquids, or a vapour with either liquid), it can be one with a higher
     * Gibbs energy than the stable split. The phases of the stable split
     * share a tangent plane that no composition lies below, so a liquid that
     * is unstable marks a split that may not be the stable one (or a feed
     * with three phases). The split from Wilson's ratios is a vapour and a
     * light liquid, and the phase it misses is a denser liquid, which the
     * liquid-like trial finds, measured against the liquid on its stable
     * root.
     */
    template <class FlashFluidState>
    static bool liquidPhaseIsStable_(const FlashFluidState& fluid_state,
                                     const FlashFluidState& incoming_state,
                                     const unsigned eosRegionIdx,
                                     const int verbosity)
    {
        using ValueType = typename FlashFluidState::ValueType;
        using ParamCache = typename FluidSystem::template ParameterCache<ValueType>;
        Dune::FieldVector<Scalar, numComponents> liquid, trial_K;
        for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
            liquid[compIdx] = Opm::getValue(fluid_state.moleFraction(oilPhaseIdx, compIdx));
            trial_K[compIdx] = Opm::getValue(incoming_state.K(compIdx));
        }
        ParamCache param_cache(eosRegionIdx);
        int stable_phase_idx = static_cast<int>(oilPhaseIdx);
        RootCoefficients liquid_coefficients;
        const bool has_coefficients = feedTangentPlane_(fluid_state, liquid, param_cache,
                                                        &stable_phase_idx, &liquid_coefficients)
                                          .has_value();
        bool is_trivial = false;
        Dune::FieldVector<Scalar, numComponents> trial_composition;
        ValueType trial_sum = 0.0;
        checkStability_(fluid_state, is_trivial, trial_K, trial_composition, trial_sum, liquid,
                        /*is_vapour_trial=*/false, stable_phase_idx, eosRegionIdx, verbosity,
                        has_coefficients ? &liquid_coefficients[stable_phase_idx] : nullptr);
        return is_trivial || trial_sum < 1.0 + stabilityTolerance;
    }

    /*!
     * \brief Michelsen's stability analysis of the mixture.
     *
     * A vapour-like and a liquid-like trial phase are each grown from the
     * mixture with checkStability_(). The mixture is stable, and so single
     * phase, when neither trial ends with a mole number sum above one. When
     * it is not, the trial compositions give the starting equilibrium ratios
     * \f$K_i = y_i / x_i\f$ for the two-phase flash.
     *
     * \param[out] isStable Whether the mixture stays in one phase.
     * \param[in,out] K Starting ratios in, refined ratios out for a two-phase mixture.
     * \param[in,out] fluid_state The mixture; a stable one gets \f$z\f$ as both phase compositions.
     * \param z The mixture composition.
     * \param eosRegionIdx The reservoir EOS region of the equation of state.
     * \param verbosity Level of debug logging.
     * \param feed_coefficients If given, the feed on both cubic roots, which
     *        the trials then do not evaluate again.
     */
    template <class FlashFluidState, class ComponentVector>
    static void phaseStabilityTest_(bool& isStable, ComponentVector& K, FlashFluidState& fluid_state, const ComponentVector& z, const unsigned eosRegionIdx, int verbosity,
                                    const RootCoefficients* feed_coefficients = nullptr)
    {
        // The trial composition is evaluated on its candidate phase root. The
        // feed composition supplies the reference fugacities on the opposite
        // root: liquid for a vapour-like trial, and vapour for a liquid-like one.
        // This opposite-root choice is an implementation convention, not a
        // consequence of the tangent-plane equations.
        const auto feed_on_root = [feed_coefficients](const int phaseIdx) {
            return feed_coefficients != nullptr ? &(*feed_coefficients)[phaseIdx] : nullptr;
        };
        OPM_FLASH_COUNT(stabilityTests);
        bool liquid_trial_is_trivial, vapour_trial_is_trivial;
        ComponentVector liquid_trial_composition, vapour_trial_composition;
        typename FlashFluidState::ValueType liquid_trial_sum, vapour_trial_sum;
        ComponentVector vapour_trial_k = K;
        ComponentVector liquid_trial_k = K;

        // Grow a vapour-like trial from a liquid reference state.
        if (verbosity == 3 || verbosity == 4) {
            OpmLog::debug("Stability test for vapor phase:");
        }
        checkStability_(fluid_state,
                        vapour_trial_is_trivial,
                        vapour_trial_k,
                        vapour_trial_composition,
                        vapour_trial_sum,
                        z,
                        /*is_vapour_trial=*/true,
                        static_cast<int>(oilPhaseIdx),
                        eosRegionIdx,
                        verbosity,
                        feed_on_root(oilPhaseIdx));
        const bool vapour_trial_finds_no_instability
            = (vapour_trial_sum < (1.0 + stabilityTolerance)) || vapour_trial_is_trivial;

        // Grow a liquid-like trial from a vapour reference state.
        if (verbosity == 3 || verbosity == 4) {
            OpmLog::debug("Stability test for liquid phase:");
        }
        checkStability_(fluid_state,
                        liquid_trial_is_trivial,
                        liquid_trial_k,
                        liquid_trial_composition,
                        liquid_trial_sum,
                        z,
                        /*is_vapour_trial=*/false,
                        static_cast<int>(gasPhaseIdx),
                        eosRegionIdx,
                        verbosity,
                        feed_on_root(gasPhaseIdx));
        const bool liquid_trial_finds_no_instability
            = (liquid_trial_sum < (1.0 + stabilityTolerance)) || liquid_trial_is_trivial;

        // Neither trial phase found a negative tangent-plane distance.
        isStable = liquid_trial_finds_no_instability && vapour_trial_finds_no_instability;
        if (isStable) {
            // A single phase has the feed composition under either phase label.
            for (int compIdx=0; compIdx<numComponents; ++compIdx){
                fluid_state.setMoleFraction(gasPhaseIdx, compIdx, z[compIdx]);
                fluid_state.setMoleFraction(oilPhaseIdx, compIdx, z[compIdx]);
            }
        }
        // The two stationary trial compositions seed the equilibrium ratios.
        else {
            const ComponentVector starting_k = K;
            for (int compIdx = 0; compIdx<numComponents; ++compIdx) {
                if (Opm::getValue(z[compIdx]) > 0.) {
                    K[compIdx]
                        = vapour_trial_composition[compIdx] / liquid_trial_composition[compIdx];
                } else {
                    K[compIdx] = 1.;
                }
            }
            // Both trials can reach the same stationary point, as where the
            // feed splits into two liquids, and their ratios of one would
            // give the split no direction. The feed is then the other phase.
            // The trial is the vapour if it is richer than the feed in the
            // components with the larger starting ratios, else the liquid.
            if (trivialSolutionMeasure_(K) < trivialSolutionTolerance) {
                const auto& trial_composition = vapour_trial_sum > liquid_trial_sum
                    ? vapour_trial_composition : liquid_trial_composition;
                Scalar lightness = 0.;
                for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
                    const Scalar ratio = Opm::getValue(starting_k[compIdx]);
                    if (Opm::getValue(z[compIdx]) > 0. && ratio > 0.) {
                        lightness += Opm::getValue(trial_composition[compIdx] - z[compIdx])
                            * std::log(ratio);
                    }
                }
                for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
                    if (Opm::getValue(z[compIdx]) > 0.) {
                        K[compIdx] = lightness > 0.
                            ? trial_composition[compIdx] / z[compIdx]
                            : z[compIdx] / trial_composition[compIdx];
                    }
                }
            }
        }
    }

    template <class ComponentVector>
    static Scalar trivialSolutionMeasure_(const ComponentVector& equilibrium_ratios)
    {
        Scalar measure = 0.;
        for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
            const Scalar equilibrium_ratio = Opm::getValue(equilibrium_ratios[compIdx]);
            if (!(equilibrium_ratio > 0.) || !std::isfinite(equilibrium_ratio)) {
                return std::numeric_limits<Scalar>::infinity();
            }
            const Scalar log_ratio = std::log(equilibrium_ratio);
            measure += log_ratio * log_ratio;
        }
        return measure;
    }

    /*!
     * \brief One trial phase of Michelsen's stability analysis.
     *
     * A trial phase with mole numbers \f$W_i = K_i z_i\f$ (vapour-like) or
     * \f$W_i = z_i / K_i\f$ (liquid-like) is driven to a stationary point of
     * the tangent-plane-distance function by successive substitution,
     *
     * \f[ K_i \leftarrow K_i R_i, \qquad
     *     R_i = \frac{f_i(\mathbf z)}{S f_i(\mathbf W / S)} \text{ (vapour)}, \quad
     *     R_i = \frac{S f_i(\mathbf W / S)}{f_i(\mathbf z)} \text{ (liquid)}, \f]
     *
     * with \f$S = \sum_i W_i\f$. The iteration has converged when
     * \f$\sum_i (R_i - 1)^2\f$ is small. It has collapsed onto the mixture
     * itself, the trivial solution, when \f$\sum_i \ln^2 K_i\f$ is small. At a
     * stationary point the tangent-plane distance of the normalised trial
     * composition is \f$-\ln S\f$, so a trial that ends with \f$S > 1\f$
     * establishes that the mixture is unstable.
     *
     * Both trials iterate \f$\ln W_i \leftarrow d_i - \ln\varphi_i(\mathbf W / S)\f$
     * with \f$d_i = \ln z_i + \ln\varphi_i(\mathbf z)\f$, a descent method for
     * the modified tangent-plane distance
     *
     * \f[ tm(\mathbf W) = 1 + \sum_i W_i \big(\ln W_i + \ln\varphi_i - d_i - 1\big)
     *                   = 1 - S \mp \sum_i W_i \ln R_i \f]
     *
     * (upper sign vapour), whose stationary points are those of the trial
     * (Michelsen, Fluid Phase Equilib. 9 (1982) 1-19). Near a critical point
     * or the stability limit the steps in \f$\ln K\f$ shrink by a factor close
     * to one and plain substitution takes hundreds of steps. Every
     * stabilityAccelerationInterval plain steps the remaining steps are
     * therefore summed from the last three, see extrapolateSubstitution_(),
     * and the extrapolated ratios are kept only if they lower \f$tm\f$ below
     * its value at the last evaluated ratios; otherwise the iteration
     * continues from the plain step. An extrapolation is shortened to change
     * no \f$\ln K_i\f$ by more than maxStabilityExtrapolation: where a fugacity
     * coefficient is clamped the identity above no longer holds, and a far
     * extrapolation could then lower \f$tm\f$ without approaching a
     * stationary point. The stationary points, the convergence and
     * trivial-solution tests are those of plain substitution.
     *
     * From the stabilityNewtonStart-th evaluation on, each evaluated point
     * takes a second-order step on \f$tm\f$ instead, see
     * stabilityNewtonStep_(), kept on the same terms as an extrapolation.
     * After a rejected one the trial goes on by substitution with
     * extrapolation. The trivial-solution test applies to the point the trial
     * would evaluate next.
     *
     * \param fluid_state The mixture at the pressure and temperature of the flash.
     * \param[out] isTrivial Whether the trial collapsed onto the mixture.
     * \param[in,out] K Starting ratios in, the trial's converged ratios out.
     * \param[out] trial_composition The normalised trial composition.
     * \param[out] trial_sum The mole number sum \f$S\f$ of the trial phase.
     * \param z The mixture composition.
     * \param is_vapour_trial Whether to grow a vapour-like or liquid-like trial.
     * \param reference_phase_idx The phase whose cubic root the feed takes as
     *        the reference of the trial.
     * \param eosRegionIdx The reservoir EOS region of the equation of state.
     * \param verbosity Level of debug logging.
     * \param reference_coefficients If given, the fugacity coefficients of the
     *        feed on that root, which the trial then does not evaluate.
     */
    template <class FlashFluidState, class ComponentVector>
    static void checkStability_(const FlashFluidState& fluid_state,
                                bool& isTrivial,
                                ComponentVector& K,
                                ComponentVector& trial_composition,
                                typename FlashFluidState::ValueType& trial_sum,
                                const ComponentVector& z,
                                bool is_vapour_trial,
                                const int reference_phase_idx,
                                const unsigned eosRegionIdx,
                                int verbosity,
                                const Dune::FieldVector<Scalar, numComponents>*
                                    reference_coefficients = nullptr)
    {
        using FlashEval = typename FlashFluidState::ValueType;
        using CubicEOS = typename Opm::CubicEOS<Scalar, FluidSystem>;
        using ParamCache = typename FluidSystem::template ParameterCache<FlashEval>;

        FlashFluidState trial_state = fluid_state;
        const int trial_phase_idx
            = is_vapour_trial ? static_cast<int>(gasPhaseIdx) : static_cast<int>(oilPhaseIdx);
        // Stability is a property of the mixture at its own pressure. A trial
        // at the other phase pressure would see the feed's fugacities shifted
        // by the pressure ratio, so its collapse onto the feed would end with
        // a mole number sum away from one and look like an instability.
        trial_state.setPressure(trial_phase_idx, fluid_state.pressure(reference_phase_idx));

        // An absent component has no fugacity ratio. Setting its undefined K
        // to one excludes it from both convergence measures below.
        for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
            if (!(Opm::getValue(z[compIdx]) > 0.)) {
                K[compIdx] = 1.;
            }
        }

        // The reference state is the feed: its fugacities p phi_i z_i do not
        // change while the trial phase grows, so they are evaluated once, in
        // the reference phase of the trial state before the trial takes over.
        for (int compIdx=0; compIdx<numComponents; ++compIdx){
            trial_state.setMoleFraction(reference_phase_idx, compIdx, z[compIdx]);
        }
        ParamCache reference_param_cache(eosRegionIdx);
        if (reference_coefficients == nullptr) {
            reference_param_cache.updatePhase(trial_state, reference_phase_idx);
        }
        ComponentVector reference_fugacities;
        for (int compIdx=0; compIdx<numComponents; ++compIdx){
            const auto reference_fugacity_coefficient = reference_coefficients != nullptr
                ? (*reference_coefficients)[compIdx]
                : CubicEOS::computeFugacityCoefficient(
                      trial_state, reference_param_cache, reference_phase_idx, compIdx);
            trial_state.setFugacityCoefficient(
                reference_phase_idx, compIdx, reference_fugacity_coefficient);
            reference_fugacities[compIdx] = trial_state.fugacity(reference_phase_idx, compIdx);
        }

        // Setup output
        if (verbosity >= 3) {
            OpmLog::debug(fmt::format("{:>10}{:>16}{:>16}", "Iteration", "K-Norm", "R-Norm"));
        }

        // The last three plain steps in ln K, newest first, and the plain
        // point to return to when an extrapolation does not lower tm.
        using FieldType = typename ComponentVector::field_type;
        std::array<ComponentVector, 3> steps{};
        int plain_steps = 0;
        bool extrapolated = false;
        ComponentVector plain_K = K;
        FieldType tm_before = 0.;
        // The forward extrapolation of a trial whose steps do not shrink.
        // escaping: the last extrapolation was one; escaped: one lowered tm
        // and the steps have not shrunk since; overshot: the last
        // extrapolation of the remaining steps did not lower tm.
        bool escaping = false;
        bool escaped = false;
        bool overshot = false;
        FieldType escape_factor = stabilityEscapeFactor;
        // newton_step: the last extrapolation was a second-order step;
        // newton_rejected: one did not lower tm, and the trial goes on by
        // substitution.
        bool newton_step = false;
        bool newton_rejected = false;

        // Grow the trial phase out of the mixture and find a stationary point
        // of the tangent-plane-distance function.
        constexpr int max_iterations = 20000;
        for (int iteration = 0; iteration < max_iterations; ++iteration) {
            OPM_FLASH_COUNT(stabilityIterations);
            // Mole numbers of the trial phase, then its normalised composition.
            for (int compIdx=0; compIdx<numComponents; ++compIdx){
                trial_composition[compIdx]
                    = is_vapour_trial ? K[compIdx] * z[compIdx] : z[compIdx] / K[compIdx];
            }
            trial_sum = std::accumulate(
                trial_composition.begin(), trial_composition.end(), FlashEval(0.0));
            for (int compIdx=0; compIdx<numComponents; ++compIdx){
                trial_composition[compIdx] /= trial_sum;
                trial_state.setMoleFraction(trial_phase_idx, compIdx, trial_composition[compIdx]);
            }

            ParamCache trial_param_cache(eosRegionIdx);
            trial_param_cache.updatePhase(trial_state, trial_phase_idx);

            // Fugacity coefficients of the trial phase.
            for (int compIdx=0; compIdx<numComponents; ++compIdx){
                const auto trial_fugacity_coefficient = CubicEOS::computeFugacityCoefficient(
                    trial_state, trial_param_cache, trial_phase_idx, compIdx);
                trial_state.setFugacityCoefficient(
                    trial_phase_idx, compIdx, trial_fugacity_coefficient);
            }

            // The substitution factors R_i of the brief.
            ComponentVector substitution_factor;
            for (int compIdx=0; compIdx<numComponents; ++compIdx){
                if (!(Opm::getValue(z[compIdx]) > 0.)) {
                    substitution_factor[compIdx] = 1.;
                    continue;
                }
                const auto trial_fugacity = trial_state.fugacity(trial_phase_idx, compIdx);
                const auto& reference_fugacity = reference_fugacities[compIdx];
                substitution_factor[compIdx] = is_vapour_trial
                    ? reference_fugacity / trial_fugacity / trial_sum
                    : trial_fugacity / reference_fugacity * trial_sum;
            }

            // The plain steps in ln K and the modified tangent-plane distance.
            // Only the extrapolation uses them: the last three plain steps
            // and tm before it, and tm of the step after it. The first plain
            // steps after an extrapolation skip their logarithms, unless a
            // second-order step follows.
            const bool takes_newton_step = !newton_rejected && iteration + 1 >= stabilityNewtonStart;
            ComponentVector step(0.);
            FieldType tm = 1. - trial_sum;
            if (extrapolated || takes_newton_step
                || plain_steps + 3 >= stabilityAccelerationInterval) {
                for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
                    if (!(Opm::getValue(z[compIdx]) > 0.)) {
                        continue;
                    }
                    step[compIdx] = log(substitution_factor[compIdx]);
                    const FieldType mole_number = trial_sum * trial_composition[compIdx];
                    tm += is_vapour_trial ? -mole_number * step[compIdx]
                                          : mole_number * step[compIdx];
                }
            }
            // A point an escape moved to is off the path of the plain steps:
            // its S is not near a stationary value even where its residual is
            // small, so it decides nothing but a trivial solution.
            const bool escape_point = extrapolated && escaping;
            if (extrapolated) {
                extrapolated = false;
                if (!(tm < tm_before) || !std::isfinite(Opm::getValue(tm))) {
                    // Continue from the plain step instead, and by
                    // substitution after a rejected second-order step.
                    K = plain_K;
                    plain_steps = 0;
                    newton_rejected = newton_rejected || newton_step;
                    overshot = !escaping && !newton_step;
                    if (escaping) {
                        escape_factor = std::max(escape_factor / stabilityEscapeGrowth,
                                                 FieldType{stabilityEscapeFactor});
                    }
                    continue;
                }
                overshot = false;
                if (escaping) {
                    escaped = true;
                    escape_factor = std::min(escape_factor * stabilityEscapeGrowth,
                                             FieldType{maxStabilityEscapeFactor});
                }
            }

            const ComponentVector evaluated_K = K;
            for (int compIdx=0; compIdx<numComponents; ++compIdx){
                K[compIdx] *= substitution_factor[compIdx];
            }
            Scalar substitution_residual = 0.0;
            for (int compIdx=0; compIdx<numComponents; ++compIdx){
                if (!(Opm::getValue(z[compIdx]) > 0.)) {
                    continue;
                }
                const auto substitution_error = Opm::getValue(substitution_factor[compIdx]) - 1.0;
                substitution_residual += substitution_error * substitution_error;
            }
            if (substitution_residual < substitutionTolerance && !escape_point) {
                isTrivial = trivialSolutionMeasure_(K) < trivialSolutionTolerance;
                if (verbosity >= 3) {
                    OpmLog::debug(fmt::format("{:>10}{:>16}", iteration, substitution_residual));
                }
                return;
            }

            // A second-order step from the evaluated point, once substitution
            // has had a few steps to settle, kept on the same terms as an
            // extrapolation.
            newton_step = false;
            if (takes_newton_step) {
                bool is_clamped = false;
                std::array<Scalar, numComponents> composition, gradient;
                for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
                    const Scalar phi = Opm::getValue(
                        trial_state.fugacityCoefficient(trial_phase_idx, compIdx));
                    is_clamped = is_clamped
                        || !(phi > minFugacityCoefficient && phi < maxFugacityCoefficient);
                    const bool is_present = Opm::getValue(z[compIdx]) > 0.;
                    composition[compIdx]
                        = is_present ? Opm::getValue(trial_composition[compIdx]) : 0.;
                    // g_i = ln W_i + ln phi_i - d_i, the negative plain step
                    // of a vapour trial and the plain step of a liquid one.
                    gradient[compIdx] = is_vapour_trial ? -Opm::getValue(step[compIdx])
                                                        : Opm::getValue(step[compIdx]);
                }
                std::array<Scalar, numComponents> growth;
                if (!is_clamped
                    && stabilityNewtonStep_(trial_param_cache, trial_phase_idx,
                                            Opm::getValue(trial_state.pressure(trial_phase_idx)),
                                            Opm::getValue(trial_state.temperature(trial_phase_idx)),
                                            composition, gradient, growth)) {
                    plain_K = K;
                    tm_before = tm;
                    for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
                        K[compIdx] = is_vapour_trial ? evaluated_K[compIdx] * growth[compIdx]
                                                     : evaluated_K[compIdx] / growth[compIdx];
                    }
                    newton_step = true;
                }
            }

            // The trial has collapsed onto the mixture when the point it
            // evaluates next is the trivial solution.
            const Scalar trivial_residual = trivialSolutionMeasure_(K);
            if (verbosity >= 3) {
                OpmLog::debug(fmt::format(
                    "{:>10}{:>16}{:>16}", iteration, trivial_residual, substitution_residual));
            }
            isTrivial = (trivial_residual < trivialSolutionTolerance);
            if (isTrivial) {
                return;
            }
            if (newton_step) {
                extrapolated = true;
                escaping = false;
                plain_steps = 0;
                continue;
            }

            steps = {step, steps[0], steps[1]};
            ++plain_steps;
            if (plain_steps < stabilityAccelerationInterval) {
                continue;
            }
            // Steps that do not shrink, s_n . s_n >= s_n . s_{n-1} > 0, have
            // no fixed point to sum towards: near a stationary point that
            // repels the iteration, or in the bottleneck where one has just
            // vanished, they grow by a factor close to one for hundreds of
            // steps. tm decreases along them, so the trial moves on along
            // its step instead, by a growing factor while tm keeps dropping.
            const FieldType newest_squared = steps[0] * steps[0];
            const FieldType along = steps[0] * steps[1];
            const FieldType slowest = overshot || escaped ? 1. - stabilityEscapeContraction : 1.;
            escaping = along > 0. && !(newest_squared < slowest * along)
                && (escaped || overshot
                    || newest_squared < maxStabilityEscapeStep * maxStabilityEscapeStep);
            ComponentVector extrapolation;
            if (!escaping) {
                escaped = false;
                escape_factor = stabilityEscapeFactor;
            }
            else {
                extrapolation = steps[0];
                extrapolation *= escape_factor;
            }
            if (escaping || extrapolateSubstitution_(steps, extrapolation)) {
                plain_K = K;
                tm_before = tm;
                const FieldType largest = extrapolation.infinity_norm();
                const FieldType shortening = largest > maxStabilityExtrapolation
                    ? maxStabilityExtrapolation / largest : FieldType{1.};
                for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
                    K[compIdx] *= exp(shortening * extrapolation[compIdx]);
                }
                extrapolated = true;
                plain_steps = 0;
            }
        }
        OPM_THROW_NOLOG(NumericalProblem, " Stability test did not converge");
    }//end checkStability

    /*!
     * \brief The sum of the steps that successive substitution has still to
     *        take, from its last three steps (newest first).
     *
     * Near convergence the steps follow the linear recurrence of the two
     * dominant eigenvalues of the iteration,
     * \f$ s_{n+1} + b_1 s_n + b_2 s_{n-1} = 0 \f$, with \f$b_1, b_2\f$ fitted
     * to the last three steps by least squares. Summing the recurrence gives
     *
     * \f[ \sum_{m \ge 1} s_{n+m}
     *     = -\frac{(b_1 + b_2)\, s_n + b_2\, s_{n-1}}{1 + b_1 + b_2}. \f]
     *
     * Where the two older steps are parallel, one eigenvalue
     * \f$\lambda = s_n \cdot s_n / s_{n-1} \cdot s_n\f$ is used:
     * \f$ \lambda s_n / (1 - \lambda) \f$ (Crowe and Nishio, AIChE J. 21
     * (1975) 528, the general dominant eigenvalue method).
     *
     * \return false where neither gives a finite sum of a contracting
     *         iteration
     */
    template <class ComponentVector>
    static bool extrapolateSubstitution_(const std::array<ComponentVector, 3>& steps,
                                         ComponentVector& extrapolation)
    {
        using FieldType = typename ComponentVector::field_type;
        const auto& [newest, middle, oldest] = steps;
        const FieldType mm = middle * middle;
        const FieldType mo = middle * oldest;
        const FieldType oo = oldest * oldest;
        const FieldType determinant = mm * oo - mo * mo;
        bool found = false;
        if (determinant > 1e-10 * mm * oo) {
            const FieldType b1 = (-(middle * newest) * oo + mo * (oldest * newest)) / determinant;
            const FieldType b2 = (-mm * (oldest * newest) + mo * (middle * newest)) / determinant;
            const FieldType denominator = 1. + b1 + b2;
            if (denominator > 1e-12) {
                for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
                    extrapolation[compIdx]
                        = -((b1 + b2) * newest[compIdx] + b2 * middle[compIdx]) / denominator;
                }
                found = true;
            }
        }
        if (!found) {
            const FieldType eigenvalue = (newest * newest) / (middle * newest);
            if (!(eigenvalue > 0. && eigenvalue < 1.)) {
                return false;
            }
            for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
                extrapolation[compIdx] = newest[compIdx] * eigenvalue / (1. - eigenvalue);
            }
        }
        for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
            if (!std::isfinite(Opm::getValue(extrapolation[compIdx]))) {
                return false;
            }
        }
        return true;
    }

    /*!
     * \brief The composition derivatives of the fugacity coefficients of a
     *        phase, \f$n\,\partial \ln\varphi_i / \partial n_j\f$ at constant
     *        temperature and pressure, with \f$n\f$ the total mole number.
     *
     * For the general two-parameter cubic of CubicEOS,
     *
     * \f[ \ln\varphi_i = \frac{B_i}{B}(Z - 1) - \ln(Z - B)
     *   + \beta \left(\frac{2 a_i}{A} - \frac{B_i}{B}\right), \quad
     *   \beta = \frac{A}{(m_1 - m_2) B} \ln\frac{Z + m_2 B}{Z + m_1 B}, \quad
     *   a_i = \sum_k x_k A_{ik}, \f]
     *
     * is differentiated with the mole fractions as independent variables,
     * \f$\partial A / \partial x_j = 2 a_j\f$, \f$\partial B / \partial x_j = B_j\f$
     * and \f$\partial Z / \partial x_j = -(F_A\,2 a_j + F_B B_j) / F_Z\f$ from the
     * cubic \f$F(Z; A, B) = 0\f$. Since \f$\ln\varphi_i\f$ is homogeneous of degree
     * zero in the mole numbers,
     * \f$n\,\partial \ln\varphi_i / \partial n_j = D_{ij} - \sum_k x_k D_{ik}\f$
     * with \f$D_{ij} = \partial \ln\varphi_i / \partial x_j\f$.
     *
     * \param cache The parameter cache, updated for the phase.
     * \param phase_idx The phase.
     * \param x The normalised phase composition.
     * \param[out] derivatives The matrix, row i for \f$\ln\varphi_i\f$.
     * \return false where the cubic is degenerate at the cached root
     */
    template <class ParamCache>
    static bool fugacityCompositionDerivatives_(
        const ParamCache& cache,
        const unsigned phase_idx,
        const Scalar pressure,
        const Scalar temperature,
        const std::array<Scalar, numComponents>& x,
        Dune::FieldMatrix<Scalar, numComponents, numComponents>& derivatives)
    {
        constexpr int n = numComponents;
        const Scalar A = Opm::getValue(cache.A(phase_idx));
        const Scalar B = Opm::getValue(cache.B(phase_idx));
        const Scalar m1 = Opm::getValue(cache.m1(phase_idx));
        const Scalar m2 = Opm::getValue(cache.m2(phase_idx));
        const Scalar Z = pressure * Opm::getValue(cache.molarVolume(phase_idx))
            / (Constants<Scalar>::R * temperature);
        if (!(A > 0. && B > 0. && Z > B)) {
            return false;
        }

        // The cubic of CubicEOS::computeMolarVolume() and its partial derivatives.
        const Scalar c2 = (m1 + m2 - 1.) * B - 1.;
        const Scalar c1 = A + m1 * m2 * B * B - (m1 + m2) * B * (B + 1.);
        const Scalar F_Z = (3. * Z + 2. * c2) * Z + c1;
        const Scalar F_A = Z - B;
        const Scalar F_B = (m1 + m2 - 1.) * Z * Z
            + (2. * m1 * m2 * B - (m1 + m2) * (2. * B + 1.)) * Z
            - A - m1 * m2 * (3. * B * B + 2. * B);
        if (!(std::abs(F_Z) > 1e-12 * (1. + std::abs(c1)))) {
            return false;
        }

        // Per component j: dZ/dx_j, and with it the x_j-derivatives of the
        // terms of ln phi_i that do not depend on i.
        const Scalar inv_A = 1. / A;
        const Scalar inv_B = 1. / B;
        const Scalar Zp2 = Z + m2 * B;
        const Scalar Zp1 = Z + m1 * B;
        const Scalar inv_Zp2 = 1. / Zp2;
        const Scalar inv_Zp1 = 1. / Zp1;
        const Scalar inv_ZmB = 1. / (Z - B);
        const Scalar inv_F_Z = 1. / F_Z;
        const Scalar coefficient = A * inv_B / (m1 - m2);
        const Scalar beta = coefficient * std::log(Zp2 * inv_Zp1);
        std::array<std::array<Scalar, n>, n> A_ij;
        std::array<Scalar, n> a, Bi, gamma, u, v, dbeta;
        Scalar mean_u = 0., mean_v = 0., mean_dbeta = 0.;
        for (int j = 0; j < n; ++j) {
            a[j] = 0.;
            for (int k = 0; k < n; ++k) {
                A_ij[j][k] = Opm::getValue(cache.aCache(phase_idx, j, k));
                a[j] += A_ij[j][k] * x[k];
            }
            Bi[j] = Opm::getValue(cache.Bi(phase_idx, j));
            gamma[j] = 2. * a[j] * inv_A - Bi[j] * inv_B;
            const Scalar dZ = -(F_A * 2. * a[j] + F_B * Bi[j]) * inv_F_Z;
            u[j] = (dZ - (Z - 1.) * Bi[j] * inv_B) * inv_B;
            v[j] = (Bi[j] - dZ) * inv_ZmB;
            dbeta[j] = beta * gamma[j]
                + coefficient * ((dZ + m2 * Bi[j]) * inv_Zp2 - (dZ + m1 * Bi[j]) * inv_Zp1);
            mean_u += x[j] * u[j];
            mean_v += x[j] * v[j];
            mean_dbeta += x[j] * dbeta[j];
        }
        // D_ij = d ln phi_i / d x_j
        //      = B_i u_j + v_j + gamma_i dbeta_j
        //        + beta (2 A_ij / A - 4 a_i a_j / A^2 + B_i B_j / B^2),
        // and with sum_j x_j A_ij = a_i, sum_j x_j a_j = A, sum_j x_j B_j = B
        // its x-weighted row sum is B_i mean_u + mean_v + gamma_i (mean_dbeta - beta).
        // The difference is symmetric, so one triangle is evaluated.
        const Scalar c_A = 2. * beta * inv_A;
        const Scalar c_aa = 4. * beta * inv_A * inv_A;
        const Scalar c_BB = beta * inv_B * inv_B;
        for (int j = 0; j < n; ++j) {
            u[j] -= mean_u;
            v[j] -= mean_v;
            dbeta[j] += beta - mean_dbeta;
        }
        for (int i = 0; i < n; ++i) {
            for (int j = 0; j <= i; ++j) {
                const Scalar value = Bi[i] * u[j] + v[j] + gamma[i] * dbeta[j]
                    + c_A * A_ij[i][j]
                    - c_aa * a[i] * a[j] + c_BB * Bi[i] * Bi[j];
                derivatives[i][j] = value;
                derivatives[j][i] = value;
            }
        }
        return true;
    }

    /*!
     * \brief A second-order step of a stability trial.
     *
     * In the variables \f$\alpha_i = 2\sqrt{W_i}\f$ the modified tangent-plane
     * distance \f$tm\f$ of checkStability_() has the gradient
     * \f$\sqrt{W_i}\,g_i\f$, \f$g_i = \ln W_i + \ln\varphi_i - d_i\f$, and, up to
     * a term \f$\delta_{ij} g_i / 2\f$ that vanishes at a stationary point, the
     * Hessian
     *
     * \f[ H_{ij} = \delta_{ij} + \sqrt{W_i W_j}\,
     *              \frac{\partial \ln\varphi_i}{\partial n_j}
     *            = \delta_{ij} + \sqrt{w_i w_j}\, S
     *              \frac{\partial \ln\varphi_i}{\partial n_j}, \f]
     *
     * the identity for an ideal mixture, where the step is a substitution
     * step (Michelsen, Fluid Phase Equilib. 9 (1982) 1-19; Michelsen and
     * Mollerup, Thermodynamic Models, 2nd ed. (2007), ch. 10). The step
     * solves \f$H\,\Delta\alpha = -\sqrt{W}\,g\f$ and is shortened to change no
     * \f$\ln W_i\f$ by more than maxStabilityNewtonStep.
     *
     * \param cache The parameter cache, updated for the trial phase.
     * \param phase_idx The trial phase.
     * \param w The normalised trial composition, zero for an absent component.
     * \param g The gradient \f$g_i\f$, zero for an absent component.
     * \param[out] growth The factors \f$W_i^{new} / W_i\f$.
     * \return false where \f$H\f$ is not positive definite or the cubic is
     *         degenerate; the trial then continues by substitution
     */
    template <class ParamCache>
    static bool stabilityNewtonStep_(const ParamCache& cache,
                                     const unsigned phase_idx,
                                     const Scalar pressure,
                                     const Scalar temperature,
                                     const std::array<Scalar, numComponents>& w,
                                     const std::array<Scalar, numComponents>& g,
                                     std::array<Scalar, numComponents>& growth)
    {
        constexpr int n = numComponents;
        Dune::FieldMatrix<Scalar, n, n> H;
        if (!fugacityCompositionDerivatives_(cache, phase_idx, pressure, temperature, w, H)) {
            return false;
        }
        std::array<Scalar, n> root_w, rhs;
        for (int i = 0; i < n; ++i) {
            root_w[i] = std::sqrt(w[i]);
            rhs[i] = -root_w[i] * g[i];
        }

        // H = L D L^T of the lower triangle of H, then the solve.
        std::array<Scalar, n> inv_diagonal;
        for (int j = 0; j < n; ++j) {
            Scalar diagonal = 1. + w[j] * H[j][j];
            for (int k = 0; k < j; ++k) {
                diagonal -= H[j][k] * H[j][k] * inv_diagonal[k];
            }
            if (!(diagonal > 1e-12)) {
                return false;
            }
            inv_diagonal[j] = 1. / diagonal;
            for (int i = j + 1; i < n; ++i) {
                // H[i][j] holds L_ij D_j while the column is built.
                Scalar entry = root_w[i] * root_w[j] * H[i][j];
                for (int k = 0; k < j; ++k) {
                    entry -= H[i][k] * H[j][k] * inv_diagonal[k];
                }
                H[i][j] = entry;
            }
        }
        for (int i = 0; i < n; ++i) {
            for (int k = 0; k < i; ++k) {
                rhs[i] -= H[i][k] * inv_diagonal[k] * rhs[k];
            }
        }
        for (int i = n - 1; i >= 0; --i) {
            rhs[i] *= inv_diagonal[i];
            for (int k = i + 1; k < n; ++k) {
                rhs[i] -= H[k][i] * inv_diagonal[i] * rhs[k];
            }
        }

        // sqrt(W_i^new / W_i) = 1 + t_i with t_i = Delta alpha_i / alpha_i,
        // shortened so that |ln W_i^new - ln W_i| <= maxStabilityNewtonStep.
        static const Scalar max_root_growth = std::exp(0.5 * maxStabilityNewtonStep);
        static const Scalar min_root_growth = std::exp(-0.5 * maxStabilityNewtonStep);
        Scalar shortening = 1.;
        for (int i = 0; i < n; ++i) {
            growth[i] = w[i] > 0. ? 0.5 * rhs[i] / root_w[i] : 0.;
            if (!std::isfinite(growth[i])) {
                return false;
            }
            if (growth[i] > max_root_growth - 1.) {
                shortening = std::min(shortening, (max_root_growth - 1.) / growth[i]);
            }
            else if (growth[i] < min_root_growth - 1.) {
                shortening = std::min(shortening, (min_root_growth - 1.) / growth[i]);
            }
        }
        for (int i = 0; i < n; ++i) {
            const Scalar root_growth = 1. + shortening * growth[i];
            growth[i] = root_growth * root_growth;
        }
        return true;
    }

    /*!
     * \brief The phase compositions from the equilibrium ratios and the
     *        liquid fraction,
     *
     * \f[ x_i = \frac{z_i}{L + (1 - L) K_i}, \qquad y_i = K_i x_i, \f]
     *
     * each renormalised to sum to one.
     */
    template <class FlashFluidState, class ComponentVector>
    static void computeLiquidVapor_(FlashFluidState& fluid_state, typename FlashFluidState::ValueType& L, ComponentVector& K, const ComponentVector& z)
    {
        // Calculate x and y, and normalize
        ComponentVector x;
        ComponentVector y;
        typename FlashFluidState::ValueType sumx=0;
        typename FlashFluidState::ValueType sumy=0;
        for (int compIdx=0; compIdx<numComponents; ++compIdx){
            x[compIdx] = z[compIdx]/(L + (1-L)*K[compIdx]);
            sumx += x[compIdx];
            y[compIdx] = (K[compIdx]*z[compIdx])/(L + (1-L)*K[compIdx]);
            sumy += y[compIdx];
        }
        x /= sumx;
        y /= sumy;

        for (int compIdx=0; compIdx<numComponents; ++compIdx){
            fluid_state.setMoleFraction(oilPhaseIdx, compIdx, x[compIdx]);
            fluid_state.setMoleFraction(gasPhaseIdx, compIdx, y[compIdx]);
        }
    }

    /*!
     * \brief The two-phase compositions by the requested method.
     *
     * \return The composition Jacobian when Newton finished the solve.
     */
    template <class FluidState, class ComponentVector>
    static auto flash_2ph(const ComponentVector& z_scalar,
                          PTFlashMethod flash_2p_method,
                          ComponentVector& K_scalar,
                          typename FluidState::ValueType& L_scalar,
                          FluidState& fluid_state_scalar,
                          const Scalar flash_tolerance,
                          const unsigned eosRegionIdx,
                          int verbosity = 0) -> std::optional<NewtonJacobian> {
        if (verbosity >= 1) {
            OpmLog::debug(fmt::format("Solve the phase compositions from K = [{}] and L = {}",
                                      fmt::join(K_scalar, " "),
                                      L_scalar));
        }

        // Calculate composition using nonlinear solver
        bool converged = false;
        std::optional<NewtonJacobian> newton_jacobian;
        // An endpoint only classifies the current K estimate, and Newton has no
        // split to refine from it. Use substitution to grow or reject the
        // absent trial phase before accepting the split.
        const auto at_endpoint = [&L_scalar] { return L_scalar == 0 || L_scalar == 1; };
        const auto composition_method = (at_endpoint() && flash_2p_method == PTFlashMethod::Newton)
            ? PTFlashMethod::Ssi
            : flash_2p_method;
        switch (composition_method) {
        case PTFlashMethod::Newton:
            if (verbosity >= 1) {
                OpmLog::debug("Calculate composition using Newton.");
            }
            newton_jacobian = newtonComposition_(K_scalar, L_scalar, fluid_state_scalar, z_scalar,
                                                 flash_tolerance, eosRegionIdx, verbosity);
            converged = true;
            break;

        case PTFlashMethod::Ssi:
            if (verbosity >= 1) {
                OpmLog::debug("Calculate composition using Successive Substitution.");
            }
            // Extrapolated: within its 100 steps plain substitution does not
            // converge next to a critical point.
            converged = successiveSubstitutionComposition_(K_scalar, L_scalar, fluid_state_scalar, z_scalar, false, flash_tolerance, eosRegionIdx, verbosity,
                                                           /*extrapolate=*/true);
            break;

        case PTFlashMethod::SsiNewton:
            converged = successiveSubstitutionComposition_(K_scalar, L_scalar, fluid_state_scalar, z_scalar, true, flash_tolerance, eosRegionIdx, verbosity);
            if (!converged && at_endpoint()) {
                if (verbosity >= 1) {
                    OpmLog::debug("Successive substitution is still at a Rachford-Rice "
                                  "endpoint; continuing it instead of starting Newton.");
                }
                converged = successiveSubstitutionComposition_(K_scalar,
                                                               L_scalar,
                                                               fluid_state_scalar,
                                                               z_scalar,
                                                               false,
                                                               flash_tolerance,
                                                               eosRegionIdx,
                                                               verbosity);
            } else if (!converged) {
                // In this method Newton is an accelerator, not the
                // guarantee: when its composition update fails to converge —
                // or a diverged iterate makes the EoS report non-finite
                // mixing parameters — switch back to plain successive
                // substitution and finish the solve with the method that is
                // robust on these states, instead of failing the whole
                // solve. Newton throws rather than returning a bad result;
                // it may already have mutated some fluid state (e.g. via
                // computeLiquidVapor_()) before throwing, but the successive-
                // substitution fallback re-derives the composition from K and
                // L and overwrites that state, so restarting it here is safe.
                const auto fall_back_to_ssi = [&](const auto& error) {
                    if (verbosity >= 1) {
                        OpmLog::debug(fmt::format(
                            "Newton did not finish the composition update ({}); "
                            "switching back to successive substitution.", error.what()));
                    }
                    converged = successiveSubstitutionComposition_(K_scalar, L_scalar, fluid_state_scalar, z_scalar, false, flash_tolerance, eosRegionIdx, verbosity,
                                                                   /*extrapolate=*/true);
                };
                try {
                    newton_jacobian = newtonComposition_(K_scalar, L_scalar, fluid_state_scalar,
                                                         z_scalar, flash_tolerance, eosRegionIdx,
                                                         verbosity);
                    converged = true;
                }
                catch (const NumericalProblem& error) {
                    fall_back_to_ssi(error);
                }
                catch (const Dune::FMatrixError& error) {
                    // FieldMatrix::solve reports a singular Jacobian with
                    // FMatrixError, which is outside the std::runtime_error hierarchy.
                    fall_back_to_ssi(error);
                }
            }
            break;
        }

        if (!converged) {
            OPM_THROW_NOLOG(NumericalProblem,
                            fmt::format("flash calculation did not get converged with {}",
                                        ptFlashMethodToString(flash_2p_method)));
        }

        // A finite L outside [0, 1] is a valid negative-flash result and is
        // classified as single-phase by flashScalar_().
        if (!std::isfinite(Opm::getValue(L_scalar))
            || !phaseCompositionsArePhysical_(fluid_state_scalar)) {
            OPM_THROW_NOLOG(
                NumericalProblem,
                fmt::format("Two-phase flash converged to a non-physical composition "
                            "with L = {} using {}",
                            Opm::getValue(L_scalar),
                            ptFlashMethodToString(flash_2p_method)));
        }
        return newton_jacobian;
    }

    template <class FlashFluidState>
    static bool phaseCompositionsArePhysical_(const FlashFluidState& fluid_state)
    {
        // Keep the variable bound independent of the fugacity-residual tolerance.
        const Scalar bound_slack
            = std::max(Scalar{1.e-8}, std::numeric_limits<Scalar>::epsilon());
        const auto is_out_of_range = [bound_slack](const Scalar value) {
            return !std::isfinite(value) || value < -bound_slack
                || value > Scalar{1} + bound_slack;
        };

        for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
            const auto liquid_mole_fraction
                = Opm::getValue(fluid_state.moleFraction(oilPhaseIdx, compIdx));
            const auto vapour_mole_fraction
                = Opm::getValue(fluid_state.moleFraction(gasPhaseIdx, compIdx));
            if (is_out_of_range(liquid_mole_fraction)
                || is_out_of_range(vapour_mole_fraction)) {
                return false;
            }
        }
        return true;
    }

    /*!
     * \brief Whether a candidate two-phase state has coincident phases.
     *
     * \f$\mathbf x = \mathbf y\f$ solves the fugacity and closure equations for
     * any \f$L\f$, so the component balance \f$z_i - L x_i - (1 - L) y_i\f$ loses
     * its dependence on \f$L\f$ and makes the Newton Jacobian singular in the
     * liquid-fraction direction. Round-off can then produce a small residual at
     * an unbounded, non-physical value of \f$L\f$.
     *
     * For each active component, the measure
     * \f$\sum_i (\ln(y_i/x_i))^2\f$ approaches zero as the phases coincide.
     * Computing the ratio from the phase compositions is important because
     * SSI may retain a uniformly scaled \f$K\f$ vector after normalising both
     * phases. A component whose ratio is undefined is omitted from this measure;
     * final-state bounds validation independently rejects non-physical mole
     * fractions. At least two defined ratios are required because normalising a
     * single active component makes its phase compositions equal for every K.
     */
    template <class FlashFluidState>
    static bool phasesCoincide_(const FlashFluidState& fluid_state)
    {
        Dune::FieldVector<Scalar, numComponents> equilibrium_ratios(1.);
        unsigned active_components = 0;
        for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
            const Scalar liquid_mole_fraction
                = Opm::getValue(fluid_state.moleFraction(oilPhaseIdx, compIdx));
            const Scalar vapour_mole_fraction
                = Opm::getValue(fluid_state.moleFraction(gasPhaseIdx, compIdx));
            if (!(liquid_mole_fraction > 0.) || !(vapour_mole_fraction > 0.)) {
                continue;
            }
            ++active_components;
            equilibrium_ratios[compIdx] = vapour_mole_fraction / liquid_mole_fraction;
        }
        return active_components >= 2
            && trivialSolutionMeasure_(equilibrium_ratios) < trivialSolutionTolerance;
    }

    //! Whether the fluid system gives, with the fugacity coefficients of a
    //! phase on values, the derivatives of their logarithms in the phase
    //! mole fractions; see gibbsNewtonComposition_().
    static constexpr bool hasFugacityDerivatives_
        = requires(const CompositionalFluidState<Scalar, FluidSystem>& fluid_state,
                   const typename FluidSystem::template ParameterCache<Scalar>& param_cache,
                   std::array<Scalar, numComponents>& coefficients,
                   std::array<std::array<Scalar, numComponents>, numComponents>& derivatives) {
              FluidSystem::fugacityCoefficientsAndDerivatives(
                  fluid_state, param_cache, 0u, coefficients, derivatives);
          };

    /*!
     * \brief Solves \f$(H + s\,\mathrm{diag}(d))\,\Delta = r\f$ for the
     *        leading n x n block, by Cholesky factorisation of the lower
     *        triangle, with the smallest shift s of 0, firstHessianShift,
     *        10 firstHessianShift, ... that leaves the matrix positive
     *        definite.
     *
     * \return false where no shift does
     */
    template <class Vector, class Matrix>
    static bool solveModifiedCholesky_(const Matrix& hessian,
                                       const Vector& diagonal,
                                       const Vector& rhs,
                                       const unsigned size,
                                       Vector& solution)
    {
        const unsigned n = std::min<unsigned>(size, std::tuple_size_v<Vector>);
        Matrix factor{};
        Scalar shift = 0.;
        for (int attempt = 0; attempt < maxHessianShifts; ++attempt) {
            bool positive_definite = true;
            for (unsigned j = 0; j < n && positive_definite; ++j) {
                Scalar pivot = hessian[j][j] + shift * diagonal[j];
                for (unsigned k = 0; k < j; ++k) {
                    pivot -= factor[j][k] * factor[j][k];
                }
                // Relative to the ideal-mixture diagonal, which is positive.
                if (!(pivot > 1e-12 * diagonal[j])) {
                    positive_definite = false;
                    break;
                }
                factor[j][j] = std::sqrt(pivot);
                for (unsigned i = j + 1; i < n; ++i) {
                    Scalar entry = hessian[i][j];
                    for (unsigned k = 0; k < j; ++k) {
                        entry -= factor[i][k] * factor[j][k];
                    }
                    factor[i][j] = entry / factor[j][j];
                }
            }
            if (positive_definite) {
                for (unsigned i = 0; i < n; ++i) {
                    Scalar entry = rhs[i];
                    for (unsigned k = 0; k < i; ++k) {
                        entry -= factor[i][k] * solution[k];
                    }
                    solution[i] = entry / factor[i][i];
                }
                for (unsigned i = n; i-- > 0;) {
                    Scalar entry = solution[i];
                    for (unsigned k = i + 1; k < n; ++k) {
                        entry -= factor[k][i] * solution[k];
                    }
                    solution[i] = entry / factor[i][i];
                }
                return true;
            }
            shift = attempt == 0 ? firstHessianShift : 10. * shift;
        }
        return false;
    }

    /*!
     * \brief Newton's method for the two-phase compositions as the
     *        minimisation of the Gibbs energy in the vapour mole numbers.
     *
     * With \f$v_i\f$ the vapour and \f$l_i = z_i - v_i\f$ the liquid mole
     * numbers per mole of feed, \f$V = \sum_i v_i\f$ and \f$L = \sum_i l_i\f$,
     * the gradient of the Gibbs energy is
     * \f$g_i = \ln f_i^{V} - \ln f_i^{L}\f$ and its Hessian
     *
     * \f[ H_{ij} = \frac{1}{V}\left(\frac{\delta_{ij}}{y_i} - 1 + \Phi^{V}_{ij}\right)
     *   + \frac{1}{L}\left(\frac{\delta_{ij}}{x_i} - 1 + \Phi^{L}_{ij}\right), \qquad
     *   \Phi_{ij} = n \frac{\partial \ln\phi_i}{\partial n_j}, \f]
     *
     * from the analytic composition derivatives of the fluid system
     * (Michelsen 1982; Michelsen and Mollerup 2007): one unknown per present
     * component instead of \f$2 N_c + 1\f$, a symmetric Hessian that is
     * positive definite at a stable split, and no automatic differentiation.
     * Where the Hessian is not positive definite, a multiple of its
     * ideal-mixture diagonal is added (solveModifiedCholesky_()); in the
     * limit the step becomes a scaled substitution step.
     *
     * The convergence test, the stall stop and the iteration limit are those
     * of the composition Newton on \f$(\mathbf x, \mathbf y, L)\f$, on its
     * residual, so that both stop at the same accuracy. The converged
     * iterate then takes the step computed there, without a further
     * evaluation. That Newton's Jacobian at the answer is returned for the
     * derivative pass.
     *
     * Mole numbers keep both phases present: a split whose answer is a
     * negative flash, with a phase amount below zero, lies outside them.
     * Where a step leaves \f$0 < v_i < z_i\f$, or Newton stalls or finds no
     * positive definite Hessian, it gives up, and the composition Newton
     * restarts from the same ratios, as without this method.
     *
     * \return nothing where the start is not a split (L outside (0, 1),
     *         fewer than two present components, coincident phases) or
     *         Newton gave up.
     */
    template <class FlashFluidState, class ComponentVector>
    static std::optional<NewtonJacobian> gibbsNewtonComposition_(ComponentVector& K,
                                                                 Scalar& L,
                                                                 FlashFluidState& fluid_state,
                                                                 const ComponentVector& z,
                                                                 const Scalar tolerance,
                                                                 const unsigned eosRegionIdx,
                                                                 const int verbosity)
    {
        using Vector = std::array<Scalar, numComponents>;
        using Matrix = std::array<Vector, numComponents>;

        // The unknowns are the vapour mole numbers of the components present
        // in the feed, by position in present; absent components stay absent
        // from both phases.
        std::array<unsigned, numComponents> present{};
        unsigned num_present = 0;
        Vector vapour{};
        Vector feed{};
        if (!(L > 0. && L < 1.)) {
            return std::nullopt;
        }
        for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
            if (!(z[compIdx] > 0.)) {
                continue;
            }
            const Scalar moles
                = z[compIdx] * (1. - L) * K[compIdx] / (L + (1. - L) * K[compIdx]);
            if (!(moles > 0. && moles < z[compIdx])) {
                return std::nullopt;
            }
            present[num_present] = compIdx;
            vapour[num_present] = moles;
            feed[num_present] = z[compIdx];
            ++num_present;
        }
        if (num_present < 2) {
            return std::nullopt;
        }

        constexpr std::size_t num_equations = numFlashUnknowns;
        Dune::FieldVector<Scalar, num_equations> residual;
        Vector liquid_composition{};
        Vector vapour_composition{};
        Scalar liquid_moles = 0.;
        Scalar vapour_moles = 0.;
        Scalar liquid_fraction = 0.;
        const auto set_compositions = [&]() {
            liquid_moles = 0.;
            vapour_moles = 0.;
            for (unsigned a = 0; a < num_present; ++a) {
                vapour_moles += vapour[a];
                liquid_moles += feed[a] - vapour[a];
            }
            for (unsigned a = 0; a < num_present; ++a) {
                liquid_composition[present[a]] = (feed[a] - vapour[a]) / liquid_moles;
                vapour_composition[present[a]] = vapour[a] / vapour_moles;
            }
            for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
                fluid_state.setMoleFraction(oilPhaseIdx, compIdx, liquid_composition[compIdx]);
                fluid_state.setMoleFraction(gasPhaseIdx, compIdx, vapour_composition[compIdx]);
            }
            liquid_fraction = liquid_moles / (liquid_moles + vapour_moles);
        };

        // The trivial solution is a stationary point of the Gibbs energy too;
        // the composition Newton rejects a start on it.
        set_compositions();
        if (phasesCoincide_(fluid_state)) {
            return std::nullopt;
        }

        using ParamCache = typename FluidSystem::template ParameterCache<Scalar>;
        ParamCache param_cache(eosRegionIdx);
        // The fugacity rows are scaled as in assembleNewton_().
        const Scalar pressure = Opm::getValue(fluid_state.pressure(oilPhaseIdx));
        Matrix liquid_derivatives{};
        Matrix vapour_derivatives{};

        // The state at the current unknowns, with its fugacity coefficients,
        // their derivatives and the residual of the composition Newton;
        // returns the residual norm, infinite where it is not finite.
        const auto evaluate = [&]() {
            OPM_FLASH_COUNT(newtonIterations);
            set_compositions();
            for (const unsigned phaseIdx : {static_cast<unsigned>(oilPhaseIdx),
                                            static_cast<unsigned>(gasPhaseIdx)}) {
                param_cache.updatePhase(fluid_state, phaseIdx);
                Vector coefficients;
                FluidSystem::fugacityCoefficientsAndDerivatives(
                    fluid_state, param_cache, phaseIdx, coefficients,
                    phaseIdx == static_cast<unsigned>(oilPhaseIdx) ? liquid_derivatives
                                                                   : vapour_derivatives);
                for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
                    fluid_state.setFugacityCoefficient(phaseIdx, compIdx, coefficients[compIdx]);
                }
            }
            Scalar liquid_sum = 0.;
            Scalar vapour_sum = 0.;
            for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
                residual[compIdx] = -z[compIdx]
                    + liquid_fraction * liquid_composition[compIdx]
                    + (1 - liquid_fraction) * vapour_composition[compIdx];
                residual[compIdx + numComponents] = (fluid_state.fugacity(oilPhaseIdx, compIdx)
                    - fluid_state.fugacity(gasPhaseIdx, compIdx)) / pressure;
                liquid_sum += liquid_composition[compIdx];
                vapour_sum += vapour_composition[compIdx];
            }
            residual[num_equations - 1] = liquid_sum - vapour_sum;
            const Scalar norm = residual.two_norm();
            return std::isfinite(norm) ? norm : std::numeric_limits<Scalar>::infinity();
        };

        // The Newton step on the present components, from the gradient and
        // Hessian of the Gibbs energy at the last evaluation.
        const auto newton_step = [&](Vector& step) {
            Vector gradient{};
            Vector ideal_diagonal{};
            Matrix hessian{};
            for (const unsigned phaseIdx : {static_cast<unsigned>(oilPhaseIdx),
                                            static_cast<unsigned>(gasPhaseIdx)}) {
                const bool liquid = phaseIdx == static_cast<unsigned>(oilPhaseIdx);
                const Vector& composition = liquid ? liquid_composition : vapour_composition;
                const Matrix& derivatives = liquid ? liquid_derivatives : vapour_derivatives;
                const Scalar moles = liquid ? liquid_moles : vapour_moles;
                for (unsigned a = 0; a < num_present; ++a) {
                    const unsigned i = present[a];
                    // n d ln phi_i / d n_j = d ln phi_i / d x_j - sum_k x_k d ln phi_i / d x_k
                    Scalar weighted = 0.;
                    for (unsigned b = 0; b < num_present; ++b) {
                        weighted += composition[present[b]] * derivatives[i][present[b]];
                    }
                    for (unsigned b = 0; b < num_present; ++b) {
                        hessian[a][b] += (derivatives[i][present[b]] - weighted - 1.) / moles;
                    }
                    const Scalar ideal = 1. / (moles * composition[i]);
                    hessian[a][a] += ideal;
                    ideal_diagonal[a] += ideal;
                }
            }
            for (unsigned a = 0; a < num_present; ++a) {
                const unsigned i = present[a];
                // -g_i = ln f_i^L - ln f_i^V
                gradient[a] = log(fluid_state.fugacity(oilPhaseIdx, i)
                                  / fluid_state.fugacity(gasPhaseIdx, i));
            }
            return solveModifiedCholesky_(hessian, ideal_diagonal, gradient, num_present, step);
        };

        // The composition Newton in (x, y, L) takes over from the start.
        const auto give_up = [verbosity](const char* reason) -> std::optional<NewtonJacobian> {
            if (verbosity >= 1) {
                OpmLog::debug(fmt::format(" The Gibbs-energy Newton {}; Newton in (x, y, L) "
                                          "restarts from the same ratios.", reason));
            }
            return std::nullopt;
        };

        constexpr unsigned max_iterations = 1000;
        bool converged = false;
        unsigned iteration = 0;
        unsigned steps_without_progress = 0;
        Scalar residual_norm = evaluate();
        Scalar progress_residual = residual_norm;
        while (iteration < max_iterations) {
            if (verbosity >= 1) {
                OpmLog::debug(fmt::format(" newton residual is {}", residual_norm));
            }
            converged = residual_norm < tolerance;
            if (converged) {
                break;
            }
            if (residual_norm < newtonProgressFactor * progress_residual) {
                progress_residual = residual_norm;
                steps_without_progress = 0;
            }
            else if (++steps_without_progress >= newtonMaxStepsWithoutProgress
                     || !std::isfinite(residual_norm)) {
                return give_up("did not halve its residual");
            }

            Vector step{};
            if (!newton_step(step)) {
                return give_up("has no positive definite Hessian");
            }
            for (unsigned a = 0; a < num_present; ++a) {
                vapour[a] += step[a];
                if (!(vapour[a] > 0. && vapour[a] < feed[a])) {
                    return give_up("leaves the mole-number bounds");
                }
            }
            residual_norm = evaluate();
            ++iteration;
        }
        if (!converged) {
            return give_up("reached the iteration limit");
        }
        // The step at the converged iterate costs a factorisation, not an
        // evaluation, and takes the answer from within the tolerance to within
        // about the square of the remaining error of the exact split. Close to
        // a critical point, where a residual just below the tolerance leaves
        // L uncertain in the fifth digit, this matters.
        Vector last_step{};
        if (newton_step(last_step)) {
            bool inside = true;
            for (unsigned a = 0; a < num_present; ++a) {
                inside = inside && vapour[a] + last_step[a] > 0.
                    && vapour[a] + last_step[a] < feed[a];
            }
            if (inside) {
                for (unsigned a = 0; a < num_present; ++a) {
                    vapour[a] += last_step[a];
                }
                set_compositions();
            }
        }

        // The compositions of the answer are in the fluid state; an absent
        // component keeps its incoming ratio.
        for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
            if (liquid_composition[compIdx] > 0) {
                K[compIdx] = vapour_composition[compIdx] / liquid_composition[compIdx];
                fluid_state.setKvalue(compIdx, K[compIdx]);
            }
        }
        L = liquid_fraction;
        fluid_state.setLvalue(L);
        return NewtonJacobian{compositionJacobian_(fluid_state, eosRegionIdx),
                              jacobianState_(fluid_state)};
    }

    /*!
     * \brief Newton's method for the two-phase compositions.
     *
     * Where the fluid system gives the composition derivatives of its
     * fugacity coefficients and the start is a split, the Gibbs-energy
     * Newton of gibbsNewtonComposition_() in N unknowns solves the same
     * equations. Near a critical point it can end on coincident phases,
     * which also solve them; the Newton below then gets a second try from
     * the same ratios, and where that fails the coincident phases go to the
     * caller, which classifies them. Otherwise:
     *
     * The unknowns are \f$(\mathbf x, \mathbf y, L)\f$ and the residuals,
     * assembled by assembleNewton_(), are the component balances, equal
     * fugacities and the closure
     *
     * \f[ z_i - L x_i - (1 - L) y_i = 0, \qquad
     *     f_i^{L} - f_i^{V} = 0, \qquad
     *     \sum_i x_i - \sum_i y_i = 0. \f]
     *
     * The Jacobian comes from automatic differentiation of the residuals in
     * the unknowns. The convergence test follows its assembly, so the
     * Jacobian returned belongs to the converged state.
     *
     * \throws NumericalProblem when Newton does not converge.
     */
    template <class FlashFluidState, class ComponentVector>
    static auto newtonComposition_(ComponentVector& K,
                                   typename FlashFluidState::ValueType& L,
                                   FlashFluidState& fluid_state,
                                   const ComponentVector& z,
                                   const Scalar tolerance,
                                   const unsigned eosRegionIdx,
                                   int verbosity,
                                   const bool gibbs = true) -> NewtonJacobian
    {
        constexpr std::size_t num_equations = numMisciblePhases * numMiscibleComponents + 1;
        constexpr std::size_t num_unknowns = numMisciblePhases * numMiscibleComponents + 1;
        using NewtonVector = Dune::FieldVector<Scalar, num_equations>;
        using NewtonMatrix = Dune::FieldMatrix<Scalar, num_equations, num_unknowns>;

        // Newton in the vapour mole numbers where the fluid system gives the
        // composition derivatives and the start is a split.
        if constexpr (hasFugacityDerivatives_
                      && std::is_same_v<typename FlashFluidState::ValueType, Scalar>) {
            const ComponentVector start_K = K;
            const auto start_L = L;
            auto gibbs_jacobian = gibbs ? gibbsNewtonComposition_(K, L, fluid_state, z, tolerance,
                                                                  eosRegionIdx, verbosity)
                                        : std::optional<NewtonJacobian>{};
            if (gibbs_jacobian) {
                if (!phasesCoincide_(fluid_state)) {
                    return *std::move(gibbs_jacobian);
                }
                if (verbosity >= 1) {
                    OpmLog::debug(" The Gibbs-energy Newton converged to coincident phases; "
                                  "Newton in (x, y, L) restarts from the same ratios.");
                }
                const auto gibbs_K = K;
                const auto gibbs_L = L;
                const auto gibbs_state = fluid_state;
                K = start_K;
                L = start_L;
                try {
                    return newtonComposition_(K, L, fluid_state, z, tolerance, eosRegionIdx,
                                              verbosity, /*gibbs=*/false);
                }
                catch (const NumericalProblem&) {
                }
                catch (const Dune::FMatrixError&) {
                }
                K = gibbs_K;
                L = gibbs_L;
                fluid_state = gibbs_state;
                return *std::move(gibbs_jacobian);
            }
        }

        NewtonVector newton_step(0.);
        NewtonVector residual(0.);
        NewtonMatrix jacobian(0.);

        // Compute x and y from K, L and Z
        computeLiquidVapor_(fluid_state, L, K, z);

        // Print initial condition
        if (verbosity >= 1) {
            OpmLog::debug(fmt::format(" the current L is {}", Opm::getValue(L)));
            std::vector<Scalar> liquid_composition_values(numComponents);
            std::vector<Scalar> vapour_composition_values(numComponents);
            for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
                liquid_composition_values[compIdx]
                    = Opm::getValue(fluid_state.moleFraction(oilPhaseIdx, compIdx));
                vapour_composition_values[compIdx]
                    = Opm::getValue(fluid_state.moleFraction(gasPhaseIdx, compIdx));
            }
            OpmLog::debug(fmt::format("Initial guess: x = [{}], y = [{}], and L = {}",
                                      fmt::join(liquid_composition_values, " "),
                                      fmt::join(vapour_composition_values, " "),
                                      Opm::getValue(L)));
        }

        // Print header
        if (verbosity == 2 || verbosity == 4) {
            OpmLog::debug(fmt::format("{:>10}{:>16}{:>16}", "Iteration", "Norm2(step)", "Norm2(Residual)"));
        }

        // Each flash unknown is an independent automatic-differentiation variable.
        using NewtonEval = DenseAd::Evaluation<Scalar, num_unknowns>;
        std::vector<NewtonEval> liquid_composition(numComponents);
        std::vector<NewtonEval> vapour_composition(numComponents);
        for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
            liquid_composition[compIdx]
                = NewtonEval(fluid_state.moleFraction(oilPhaseIdx, compIdx), compIdx);
            const unsigned idx = compIdx + numComponents;
            vapour_composition[compIdx]
                = NewtonEval(fluid_state.moleFraction(gasPhaseIdx, compIdx), idx);
        }
        auto liquid_fraction = NewtonEval(L, num_unknowns - 1);

        // This state carries derivatives with respect to the Newton unknowns.
        CompositionalFluidState<NewtonEval, FluidSystem> newton_state;
        for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
            newton_state.setMoleFraction(
                FluidSystem::oilPhaseIdx, compIdx, liquid_composition[compIdx]);
            newton_state.setMoleFraction(
                FluidSystem::gasPhaseIdx, compIdx, vapour_composition[compIdx]);
            newton_state.setKvalue(compIdx,
                                   vapour_composition[compIdx] / liquid_composition[compIdx]);
        }
        newton_state.setLvalue(liquid_fraction);
        newton_state.setPressure(FluidSystem::oilPhaseIdx,
                                 fluid_state.pressure(FluidSystem::oilPhaseIdx));
        newton_state.setPressure(FluidSystem::gasPhaseIdx,
                                 fluid_state.pressure(FluidSystem::gasPhaseIdx));

        // Preserve the caller's saturations, although they do not enter the
        // current flash residual.
        newton_state.setSaturation(FluidSystem::gasPhaseIdx,
                                   fluid_state.saturation(FluidSystem::gasPhaseIdx));
        newton_state.setSaturation(FluidSystem::oilPhaseIdx,
                                   fluid_state.saturation(FluidSystem::oilPhaseIdx));
        newton_state.setTemperature(fluid_state.temperature(0));

        // Reject the degenerate root before assembling its singular Jacobian.
        // The hybrid method can recover by returning to successive substitution.
        if (phasesCoincide_(newton_state)) {
            OPM_THROW_NOLOG(NumericalProblem,
                            " Newton was started from the trivial solution, where the "
                            "composition Jacobian is singular in the liquid fraction");
        }

        using ParamCache = typename FluidSystem::template ParameterCache<NewtonEval>;
        ParamCache paramCache(eosRegionIdx);

        for (unsigned phaseIdx = 0; phaseIdx < numMisciblePhases; ++phaseIdx) {
            paramCache.updatePhase(newton_state, phaseIdx);
            for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
                NewtonEval fugacity_coefficient
                    = FluidSystem::fugacityCoefficient(newton_state, paramCache, phaseIdx, compIdx);
                newton_state.setFugacityCoefficient(phaseIdx, compIdx, fugacity_coefficient);
            }
        }
        bool converged = false;
        unsigned iteration = 0;
        constexpr unsigned max_iterations = 1000;
        unsigned steps_without_progress = 0;
        Scalar progress_residual = std::numeric_limits<Scalar>::quiet_NaN();
        while (iteration < max_iterations) {
            OPM_FLASH_COUNT(newtonIterations);
            assembleNewton_<CompositionalFluidState<NewtonEval, FluidSystem>,
                            ComponentVector,
                            num_unknowns,
                            num_equations>(newton_state, z, jacobian, residual);
            const Scalar residual_norm = residual.two_norm();
            if (verbosity >= 1) {
                OpmLog::debug(fmt::format(" newton residual is {}", residual_norm));
            }
            converged = residual_norm < tolerance;
            if (converged) {
                break;
            }
            // Stop a Newton that does not converge, so that the hybrid method
            // falls back to substitution from the same ratios at once.
            if (iteration == 0) {
                progress_residual = residual_norm;
            }
            if (residual_norm < newtonProgressFactor * progress_residual) {
                progress_residual = residual_norm;
                steps_without_progress = 0;
            } else if (++steps_without_progress >= newtonMaxStepsWithoutProgress
                       || !std::isfinite(residual_norm)) {
                OPM_THROW_NOLOG(NumericalProblem,
                                fmt::format(" Newton composition update did not halve its "
                                            "residual in {} iterations (residual {})",
                                            newtonMaxStepsWithoutProgress,
                                            residual_norm));
            }

            jacobian.solve(newton_step, residual);
            constexpr Scalar damping_factor = 1.0;
            // updating x and y
            for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
                liquid_composition[compIdx] -= newton_step[compIdx] * damping_factor;
                vapour_composition[compIdx]
                    -= newton_step[compIdx + numComponents] * damping_factor;
            }
            liquid_fraction -= newton_step[num_equations - 1] * damping_factor;

            for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
                newton_state.setMoleFraction(
                    FluidSystem::oilPhaseIdx, compIdx, liquid_composition[compIdx]);
                newton_state.setMoleFraction(
                    FluidSystem::gasPhaseIdx, compIdx, vapour_composition[compIdx]);
                newton_state.setKvalue(compIdx,
                                       vapour_composition[compIdx] / liquid_composition[compIdx]);
            }
            newton_state.setLvalue(liquid_fraction);

            for (unsigned phaseIdx = 0; phaseIdx < numMisciblePhases; ++phaseIdx) {
                paramCache.updatePhase(newton_state, phaseIdx);
                for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
                    NewtonEval fugacity_coefficient = FluidSystem::fugacityCoefficient(
                        newton_state, paramCache, phaseIdx, compIdx);
                    newton_state.setFugacityCoefficient(phaseIdx, compIdx, fugacity_coefficient);
                }
            }
            ++iteration;
        }
        if (verbosity >= 1) {
            fmt::memory_buffer buf;
            for (unsigned equation_idx = 0; equation_idx < num_equations; ++equation_idx) {
                for (unsigned unknown_idx = 0; unknown_idx < num_unknowns; ++unknown_idx) {
                    fmt::format_to(
                        std::back_inserter(buf), " {}", jacobian[equation_idx][unknown_idx]);
                }
                fmt::format_to(std::back_inserter(buf), "\n");
            }
            OpmLog::debug(fmt::to_string(buf));
        }
        if (!converged) {
            OPM_THROW_NOLOG(NumericalProblem,
                            fmt::format(" Newton composition update did not converge "
                                        "within {} iterations",
                                        max_iterations));
        }

        // A small equation residual does not enforce composition bounds. A
        // finite L outside [0, 1] remains a valid negative-flash result.
        if (!std::isfinite(Opm::getValue(liquid_fraction))
            || !phaseCompositionsArePhysical_(newton_state)) {
            OPM_THROW_NOLOG(
                NumericalProblem,
                fmt::format(" Newton composition update converged to a non-physical "
                            "composition with L = {}",
                            Opm::getValue(liquid_fraction)));
        }

        // Copy the converged unknowns to the caller and the explicit K/L outputs.
        for (unsigned idx = 0; idx < numComponents; ++idx) {
            const auto liquid_mole_fraction
                = Opm::getValue(newton_state.moleFraction(oilPhaseIdx, idx));
            fluid_state.setMoleFraction(FluidSystem::oilPhaseIdx, idx, liquid_mole_fraction);
            const auto vapour_mole_fraction
                = Opm::getValue(newton_state.moleFraction(gasPhaseIdx, idx));
            fluid_state.setMoleFraction(FluidSystem::gasPhaseIdx, idx, vapour_mole_fraction);
            // An absent component has y/x = 0/0 and keeps its incoming ratio.
            if (liquid_mole_fraction > 0) {
                const auto equilibrium_ratio = Opm::getValue(newton_state.K(idx));
                fluid_state.setKvalue(idx, equilibrium_ratio);
                K[idx] = equilibrium_ratio;
            }
        }
        L = Opm::getValue(liquid_fraction);
        fluid_state.setLvalue(L);
        return {jacobian, jacobianState_(fluid_state)};
    }

    /*!
     * \brief The residual and Jacobian of newtonComposition_() at the current
     *        state, whose values carry derivatives in the unknowns.
     */
    template <typename FlashFluidState,
              typename ComponentVector,
              std::size_t num_unknowns,
              std::size_t num_equations>
    static void assembleNewton_(const FlashFluidState& fluid_state,
                                const ComponentVector& overall_composition,
                                Dune::FieldMatrix<double, num_equations, num_unknowns>& jacobian,
                                Dune::FieldVector<double, num_equations>& residual)
    {
        using Eval = DenseAd::Evaluation<double, num_unknowns>;
        std::vector<Eval> liquid_composition(numComponents);
        std::vector<Eval> vapour_composition(numComponents);
        for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
            liquid_composition[compIdx] = fluid_state.moleFraction(oilPhaseIdx, compIdx);
            vapour_composition[compIdx] = fluid_state.moleFraction(gasPhaseIdx, compIdx);
        }
        const Eval& liquid_fraction = fluid_state.L();
        jacobian = 0.;
        residual = 0.;
        // Fugacities are of the order of the pressure, so their rows are
        // scaled by it: an absolute tolerance on raw differences sits at the
        // round-off floor of the EoS at reservoir pressure.
        const double pref = Opm::getValue(fluid_state.pressure(oilPhaseIdx));
        for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
            {
                // z - L*x - (1-L) * y
                const auto component_balance = -overall_composition[compIdx]
                    + liquid_fraction * liquid_composition[compIdx]
                    + (1 - liquid_fraction) * vapour_composition[compIdx];
                residual[compIdx] = Opm::getValue(component_balance);
                for (unsigned unknown_idx = 0; unknown_idx < num_unknowns; ++unknown_idx) {
                    jacobian[compIdx][unknown_idx] = component_balance.derivative(unknown_idx);
                }
            }

            {
                // (f_liquid - f_vapor) / p = 0
                const auto fugacity_difference = (fluid_state.fugacity(oilPhaseIdx, compIdx)
                    - fluid_state.fugacity(gasPhaseIdx, compIdx)) / pref;
                residual[compIdx + numComponents] = Opm::getValue(fugacity_difference);
                for (unsigned unknown_idx = 0; unknown_idx < num_unknowns; ++unknown_idx) {
                    jacobian[compIdx + numComponents][unknown_idx]
                        = fugacity_difference.derivative(unknown_idx);
                }
            }
        }
        // sum(x) - sum(y) = 0
        Eval liquid_composition_sum = 0.;
        Eval vapour_composition_sum = 0.;
        for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
            liquid_composition_sum += liquid_composition[compIdx];
            vapour_composition_sum += vapour_composition[compIdx];
        }
        const auto composition_closure = liquid_composition_sum - vapour_composition_sum;
        residual[num_equations - 1] = Opm::getValue(composition_closure);
        for (unsigned unknown_idx = 0; unknown_idx < num_unknowns; ++unknown_idx) {
            jacobian[num_equations - 1][unknown_idx] = composition_closure.derivative(unknown_idx);
        }
    }

    //! The values the composition Jacobian depends on.
    template <class FlashFluidState>
    static JacobianState jacobianState_(const FlashFluidState& fluid_state)
    {
        JacobianState state{};
        for (unsigned compIdx = 0; compIdx < numMiscibleComponents; ++compIdx) {
            state[compIdx] = Opm::getValue(fluid_state.moleFraction(oilPhaseIdx, compIdx));
            state[compIdx + numMiscibleComponents]
                = Opm::getValue(fluid_state.moleFraction(gasPhaseIdx, compIdx));
        }
        // L is the last flash unknown, as in newtonComposition_().
        constexpr std::size_t liquid_fraction_idx = numFlashUnknowns - 1;
        state[liquid_fraction_idx] = Opm::getValue(fluid_state.L());
        state[liquid_fraction_idx + 1] = Opm::getValue(fluid_state.pressure(oilPhaseIdx));
        state[liquid_fraction_idx + 2] = Opm::getValue(fluid_state.pressure(gasPhaseIdx));
        state[liquid_fraction_idx + 3] = Opm::getValue(fluid_state.temperature(0));
        return state;
    }

    /*!
     * \brief The Jacobian of the newtonComposition_() residuals in
     *        \f$\mathbf u = (\mathbf x, \mathbf y, L)\f$ at a scalar state.
     */
    template <typename FlashFluidStateScalar>
    static Dune::FieldMatrix<Scalar, numFlashUnknowns, numFlashUnknowns>
    compositionJacobian_(const FlashFluidStateScalar& fluid_state_scalar,
                         const unsigned eosRegionIdx)
    {
        constexpr std::size_t num_equations = numFlashUnknowns;
        constexpr std::size_t num_flash_unknowns = numFlashUnknowns;
        using UnknownEval = Opm::DenseAd::Evaluation<double, num_flash_unknowns>;
        using ScalarComponentVector = Dune::FieldVector<double, numComponents>;
        using UnknownFluidState = Opm::CompositionalFluidState<UnknownEval, FluidSystem>;

        UnknownFluidState unknown_derivative_state;
        // The overall composition enters the residual but not its Jacobian.
        ScalarComponentVector overall_composition;
        for (unsigned  comp_idx = 0; comp_idx < numComponents; ++comp_idx) {
            overall_composition[comp_idx]
                = Opm::getValue(fluid_state_scalar.moleFraction(comp_idx));
        }
        for (unsigned comp_idx = 0; comp_idx < numComponents; ++comp_idx) {
            const auto liquid_mole_fraction
                = UnknownEval(fluid_state_scalar.moleFraction(oilPhaseIdx, comp_idx), comp_idx);
            unknown_derivative_state.setMoleFraction(oilPhaseIdx, comp_idx, liquid_mole_fraction);
            const unsigned idx = comp_idx + numComponents;
            const auto vapour_mole_fraction
                = UnknownEval(fluid_state_scalar.moleFraction(gasPhaseIdx, comp_idx), idx);
            unknown_derivative_state.setMoleFraction(gasPhaseIdx, comp_idx, vapour_mole_fraction);
            unknown_derivative_state.setKvalue(comp_idx,
                                               vapour_mole_fraction / liquid_mole_fraction);
        }
        const auto liquid_fraction = UnknownEval(fluid_state_scalar.L(), num_flash_unknowns - 1);
        unknown_derivative_state.setLvalue(liquid_fraction);
        unknown_derivative_state.setPressure(oilPhaseIdx, fluid_state_scalar.pressure(oilPhaseIdx));
        unknown_derivative_state.setPressure(gasPhaseIdx, fluid_state_scalar.pressure(gasPhaseIdx));
        unknown_derivative_state.setTemperature(fluid_state_scalar.temperature(0));

        using UnknownParamCache = typename FluidSystem::template ParameterCache<UnknownEval>;
        UnknownParamCache unknown_param_cache(eosRegionIdx);
        for (unsigned phase_idx = 0; phase_idx < numMisciblePhases; ++phase_idx) {
            unknown_param_cache.updatePhase(unknown_derivative_state, phase_idx);
            for (unsigned comp_idx = 0; comp_idx < numComponents; ++comp_idx) {
                UnknownEval fugacity_coefficient = FluidSystem::fugacityCoefficient(
                    unknown_derivative_state, unknown_param_cache, phase_idx, comp_idx);
                unknown_derivative_state.setFugacityCoefficient(
                    phase_idx, comp_idx, fugacity_coefficient);
            }
        }

        using UnknownResidual = Dune::FieldVector<Scalar, num_equations>;
        using UnknownJacobian = Dune::FieldMatrix<Scalar, num_equations, num_flash_unknowns>;
        UnknownResidual unknown_residual;
        UnknownJacobian unknown_jacobian;

        assembleNewton_<UnknownFluidState,
                        ScalarComponentVector,
                        num_flash_unknowns,
                        num_equations>(
            unknown_derivative_state, overall_composition, unknown_jacobian, unknown_residual);
        return unknown_jacobian;
    }

    /*!
     * \brief Gives the converged flash result the derivatives of the caller.
     *
     * The flash is solved on scalars; the compositions it returns are then
     * functions of the caller's variables through the equations they
     * satisfy. Single-phase results need no work, as \f$x = y = z\f$.
     */
    template <typename FlashFluidStateScalar, typename FluidState>
    static void updateDerivatives_(const FlashFluidStateScalar& fluid_state_scalar,
                                   FluidState& fluid_state,
                                   const unsigned eosRegionIdx,
                                   bool is_single_phase,
                                   const std::optional<NewtonJacobian>& newton_jacobian)
    {
        if (!is_single_phase) {
            updateDerivativesTwoPhase_(fluid_state_scalar, fluid_state, eosRegionIdx,
                                       newton_jacobian);
        } else {
            updateDerivativesSinglePhase_(fluid_state_scalar, fluid_state);
        }
    }

    /*!
     * \brief Derivatives of a two-phase result by the implicit function theorem.
     *
     * With the flash residuals \f$F(\mathbf u, \mathbf s) = 0\f$ in the
     * unknowns \f$\mathbf u = (\mathbf x, \mathbf y, L)\f$ and the state
     * variables \f$\mathbf s = (p_o, p_g, [T,] \mathbf z)\f$,
     *
     * \f[ \frac{\partial \mathbf u}{\partial \mathbf s}
     *   = - \left( \frac{\partial F}{\partial \mathbf u} \right)^{-1}
     *       \frac{\partial F}{\partial \mathbf s}, \f]
     *
     * and the chain rule through the caller's derivatives of \f$\mathbf s\f$
     * gives those of \f$\mathbf u\f$. A Newton solve that converged at exactly
     * this state already assembled \f$\partial F / \partial \mathbf u\f$.
     * Each phase is at its own pressure, and the two pressures are separate
     * state variables: a capillary pressure makes their values differ, and
     * their derivatives need not agree.
     */
    template <typename FlashFluidStateScalar, typename FluidState>
    static void updateDerivativesTwoPhase_(const FlashFluidStateScalar& fluid_state_scalar,
                                           FluidState& fluid_state,
                                           const unsigned eosRegionIdx,
                                           const std::optional<NewtonJacobian>& newton_jacobian)
    {
        using InputEval = typename FluidState::ValueType;
        using ComponentVector = Dune::FieldVector<InputEval, numComponents>;
        ComponentVector z;
        for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
            z[compIdx] = fluid_state.moleFraction(compIdx);
        }

        constexpr std::size_t num_equations = numMisciblePhases * numMiscibleComponents + 1;
        // The oil and gas pressures, the temperature of a thermal flash, then z.
        constexpr unsigned oil_pressure_idx = 0;
        constexpr unsigned gas_pressure_idx = 1;
        constexpr unsigned temperature_idx = 2;
        constexpr unsigned composition_offset = temperature_idx + (isThermal ? 1 : 0);
        constexpr std::size_t num_state_variables = composition_offset + numComponents;
        using StateEval = Opm::DenseAd::Evaluation<double, num_state_variables>;
        using StateComponentVector = Dune::FieldVector<StateEval, numComponents>;
        using StateFluidState = Opm::CompositionalFluidState<StateEval, FluidSystem>;

        // Evaluate F with s = (p_o, p_g, [T], z) as independent AD variables while
        // holding the converged flash unknowns u = (x, y, L) fixed.
        StateFluidState state_derivative_state;
        StateComponentVector state_composition;
        state_derivative_state.setPressure(
            FluidSystem::oilPhaseIdx,
            StateEval(fluid_state_scalar.pressure(FluidSystem::oilPhaseIdx), oil_pressure_idx));
        state_derivative_state.setPressure(
            FluidSystem::gasPhaseIdx,
            StateEval(fluid_state_scalar.pressure(FluidSystem::gasPhaseIdx), gas_pressure_idx));

        if constexpr (isThermal) {
            // set the temperature with derivatives
            const StateEval state_temperature
                = StateEval(fluid_state_scalar.temperature(0), temperature_idx);
            state_derivative_state.setTemperature(state_temperature);
        } else {
            // set the temperature as a scalar
            state_derivative_state.setTemperature(Opm::getValue(fluid_state_scalar.temperature(0)));
        }

        for (unsigned idx = 0; idx < numComponents; ++idx) {
            state_composition[idx] = StateEval(Opm::getValue(z[idx]), idx + composition_offset);
        }
        // The converged flash unknowns are constants in this derivative pass.
        for (unsigned idx = 0; idx < numComponents; ++idx) {
            const auto liquid_mole_fraction = fluid_state_scalar.moleFraction(oilPhaseIdx, idx);
            state_derivative_state.setMoleFraction(
                FluidSystem::oilPhaseIdx, idx, liquid_mole_fraction);
            const auto vapour_mole_fraction = fluid_state_scalar.moleFraction(gasPhaseIdx, idx);
            state_derivative_state.setMoleFraction(
                FluidSystem::gasPhaseIdx, idx, vapour_mole_fraction);
            const auto equilibrium_ratio = fluid_state_scalar.K(idx);
            state_derivative_state.setKvalue(idx, equilibrium_ratio);
        }
        const auto scalar_liquid_fraction = fluid_state_scalar.L();
        state_derivative_state.setLvalue(scalar_liquid_fraction);
        // Saturations do not enter the flash residual and remain unset here.
        using StateParamCache = typename FluidSystem::template ParameterCache<StateEval>;
        StateParamCache state_param_cache(eosRegionIdx);
        for (unsigned phase_idx = 0; phase_idx < numMisciblePhases; ++phase_idx) {
            state_param_cache.updatePhase(state_derivative_state, phase_idx);
            for (unsigned comp_idx = 0; comp_idx < numComponents; ++comp_idx) {
                StateEval fugacity_coefficient = FluidSystem::fugacityCoefficient(
                    state_derivative_state, state_param_cache, phase_idx, comp_idx);
                state_derivative_state.setFugacityCoefficient(
                    phase_idx, comp_idx, fugacity_coefficient);
            }
        }

        using StateResidual = Dune::FieldVector<Scalar, num_equations>;
        using StateJacobian = Dune::FieldMatrix<Scalar, num_equations, num_state_variables>;
        StateJacobian state_jacobian;
        StateResidual state_residual;

        // This gives the state-variable Jacobian dF/ds.
        assembleNewton_<StateFluidState, StateComponentVector, num_state_variables, num_equations>(
            state_derivative_state, state_composition, state_jacobian, state_residual);

        // dF/du, from the Newton solve if it converged at exactly this state.
        using UnknownJacobian = Dune::FieldMatrix<Scalar, num_equations, numFlashUnknowns>;
        UnknownJacobian unknown_jacobian
            = (newton_jacobian && newton_jacobian->state == jacobianState_(fluid_state_scalar))
            ? newton_jacobian->jacobian
            : compositionJacobian_(fluid_state_scalar, eosRegionIdx);

        // DUNE 2.6 cannot solve directly with a matrix right-hand side, so form
        // the inverse explicitly before multiplying the state Jacobian.
        // StateJacobian xx;
        // unknown_jacobian.solve(xx, state_jacobian);
        unknown_jacobian.invert();
        state_jacobian.template leftmultiply<UnknownJacobian>(unknown_jacobian);
        // state_jacobian now stores (dF/du)^-1 dF/ds; the minus sign is
        // applied while transferring each sensitivity below.

        // Apply du/ds = -(dF/du)^-1 dF/ds, then compose it with the
        // caller's derivatives of s.
        const auto& oil_pressure = fluid_state.pressure(FluidSystem::oilPhaseIdx);
        const auto& gas_pressure = fluid_state.pressure(FluidSystem::gasPhaseIdx);
        // at the moment, the temperature is the same for both phases
        // input_temperature is not used for non-thermal case
        [[maybe_unused]] const auto& input_temperature = fluid_state.temperature(0);
        const auto with_derivatives = [&](const Scalar value, const unsigned unknown_idx) {
            const auto& sensitivity = state_jacobian[unknown_idx];
            InputEval result = value;
            for (unsigned idx = 0; idx < InputEval::numVars; ++idx) {
                double derivative = sensitivity[oil_pressure_idx] * oil_pressure.derivative(idx)
                    + sensitivity[gas_pressure_idx] * gas_pressure.derivative(idx);
                if constexpr (isThermal) {
                    derivative += sensitivity[temperature_idx] * input_temperature.derivative(idx);
                }
                for (unsigned cIdx = 0; cIdx < numComponents; ++cIdx) {
                    derivative += sensitivity[cIdx + composition_offset] * z[cIdx].derivative(idx);
                }
                result.setDerivative(idx, -derivative);
            }
            return result;
        };

        // u is ordered as x, y, then L.
        for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
            fluid_state.setMoleFraction(
                FluidSystem::oilPhaseIdx,
                compIdx,
                with_derivatives(fluid_state_scalar.moleFraction(FluidSystem::oilPhaseIdx, compIdx),
                                 compIdx));
            fluid_state.setMoleFraction(
                FluidSystem::gasPhaseIdx,
                compIdx,
                with_derivatives(fluid_state_scalar.moleFraction(FluidSystem::gasPhaseIdx, compIdx),
                                 compIdx + numComponents));
        }
        fluid_state.setLvalue(with_derivatives(scalar_liquid_fraction, 2 * numComponents));
    } //end updateDerivativesTwoPhase

    /*!
     * \brief A single-phase result: both phases take the mixture composition,
     *        and the liquid fraction carries no derivatives.
     */
    template <typename FlashFluidStateScalar, typename FluidState>
    static void updateDerivativesSinglePhase_(const FlashFluidStateScalar& fluid_state_scalar,
                                              FluidState& fluid_state)
    {
        using InputEval = typename FluidState::ValueType;
        // Conversion from the scalar result gives the phase label zero derivatives.
        InputEval liquid_fraction = fluid_state_scalar.L();

        // A single phase uses the overall composition under both phase labels.
        for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
            fluid_state.setMoleFraction(FluidSystem::oilPhaseIdx, compIdx, fluid_state.moleFraction(compIdx) );
            fluid_state.setMoleFraction(FluidSystem::gasPhaseIdx, compIdx, fluid_state.moleFraction(compIdx) );
        }
        fluid_state.setLvalue(liquid_fraction);
    } //end updateDerivativesSinglePhase

    /*!
     * \brief The Gibbs energy of a two-phase split, per mole of feed and
     *        divided by RT, up to a constant,
     *
     * \f[ L \sum_i x_i \ln f_i^{L} + (1 - L) \sum_i y_i \ln f_i^{V}, \f]
     *
     * from the fugacities in the fluid state, each phase at its own
     * pressure. Absent components do not contribute.
     */
    template <class FlashFluidState, class ComponentVector>
    static typename ComponentVector::field_type
    splitGibbsEnergy_(const FlashFluidState& fluid_state,
                      const typename ComponentVector::field_type& L,
                      const ComponentVector& z)
    {
        typename ComponentVector::field_type gibbs = 0.;
        for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
            if (!(Opm::getValue(z[compIdx]) > 0.)) {
                continue;
            }
            const auto x = fluid_state.moleFraction(oilPhaseIdx, compIdx);
            const auto y = fluid_state.moleFraction(gasPhaseIdx, compIdx);
            gibbs += L * x * log(fluid_state.fugacity(oilPhaseIdx, compIdx))
                + (1. - L) * y * log(fluid_state.fugacity(gasPhaseIdx, compIdx));
        }
        return gibbs;
    }

    /*!
     * \brief The sum of the steps that successive substitution has still to
     *        take, from its last three steps (newest first).
     *
     * Near convergence the steps follow the linear recurrence of the two
     * dominant eigenvalues of the iteration,
     * \f$ s_{n+1} + b_1 s_n + b_2 s_{n-1} = 0 \f$, with \f$b_1, b_2\f$ fitted
     * to the last three steps by least squares. Summing the recurrence gives
     *
     * \f[ \sum_{m \ge 1} s_{n+m}
     *     = -\frac{(b_1 + b_2)\, s_n + b_2\, s_{n-1}}{1 + b_1 + b_2}. \f]
     *
     * Where the two older steps are parallel, one eigenvalue
     * \f$\lambda = s_n \cdot s_n / s_{n-1} \cdot s_n\f$ is used:
     * \f$ \lambda s_n / (1 - \lambda) \f$.
     *
     * \return false where neither gives a finite sum of a contracting
     *         iteration
     */
    template <class ComponentVector>
    static bool extrapolateSubstitution_(const std::array<ComponentVector, 3>& steps,
                                         ComponentVector& extrapolation)
    {
        using FieldType = typename ComponentVector::field_type;
        const auto& [newest, middle, oldest] = steps;
        const FieldType mm = middle * middle;
        const FieldType mo = middle * oldest;
        const FieldType oo = oldest * oldest;
        const FieldType determinant = mm * oo - mo * mo;
        bool found = false;
        if (determinant > 1e-10 * mm * oo) {
            const FieldType b1 = (-(middle * newest) * oo + mo * (oldest * newest)) / determinant;
            const FieldType b2 = (-mm * (oldest * newest) + mo * (middle * newest)) / determinant;
            const FieldType denominator = 1. + b1 + b2;
            if (denominator > 1e-12) {
                for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
                    extrapolation[compIdx]
                        = -((b1 + b2) * newest[compIdx] + b2 * middle[compIdx]) / denominator;
                }
                found = true;
            }
        }
        if (!found) {
            const FieldType eigenvalue = (newest * newest) / (middle * newest);
            if (!(eigenvalue > 0. && eigenvalue < 1.)) {
                return false;
            }
            for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
                extrapolation[compIdx] = newest[compIdx] * eigenvalue / (1. - eigenvalue);
            }
        }
        for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
            if (!std::isfinite(Opm::getValue(extrapolation[compIdx]))) {
                return false;
            }
        }
        return true;
    }

    /*!
     * \brief Successive substitution for the two-phase compositions.
     *
     * Each step recomputes the compositions from the current ratios, then
     * updates the ratios by the fugacity ratio,
     *
     * \f[ K_i \leftarrow K_i \frac{f_i^{L}}{f_i^{V}}, \f]
     *
     * until \f$\| f^{L} / f^{V} - 1 \|\f$ is below tolerance. As a
     * conditioner for Newton it takes a few steps; on its own it may take
     * many.
     *
     * At a Rachford-Rice endpoint the absent phase is normalised separately,
     * so \f$y_i = K_i x_i\f$ no longer holds. There we update
     * \f$K_i = \phi_i^L p^L / (\phi_i^V p^V)\f$ directly and require the
     * relative K update to converge. An intermediate endpoint is not a
     * single-phase result: subsequent updates can recover an interior split.
     *
     * Near a critical point, where the two phases become alike, the steps in
     * \f$\ln K\f$ shrink by a factor that tends to one, and plain
     * substitution needs thousands of steps. With \p extrapolate, every
     * substitutionAccelerationInterval plain steps of an interior split the
     * remaining steps are summed from the two dominant eigenvalues of the
     * last three (general dominant eigenvalue method,
     * extrapolateSubstitution_()), which extrapolates \f$\ln K\f$.
     * Substitution never increases the Gibbs energy of the split, see
     * splitGibbsEnergy_(); the extrapolated ratios are kept only if they
     * lower it, otherwise the iteration continues from the plain step.
     */
    template <class FlashFluidState, class ComponentVector>
    static bool successiveSubstitutionComposition_(ComponentVector& K,
                                                   typename ComponentVector::field_type& L,
                                                   FlashFluidState& fluid_state,
                                                   const ComponentVector& z,
                                                   const bool run_newton_afterwards,
                                                   const Scalar flash_tolerance,
                                                   const unsigned eosRegionIdx,
                                                   const int verbosity,
                                                   const bool extrapolate = false)
    {
        // Limit conditioning passes before Newton; standalone substitution runs
        // longer. A warm start without a split near its ratios only ends at
        // the limit, so the extrapolation keeps it.
        const int max_iterations = run_newton_afterwards ? maxHybridSubstitutionSteps : 100;

        // Print initial guess
        if (verbosity >= 1) {
            OpmLog::debug(fmt::format("Initial guess: K = [{}] and L = {}", fmt::join(K, " "), L));
        }

        if (verbosity == 2 || verbosity == 4) {
            // Print header
            const int fugacity_width = (numComponents * 12) / 2;
            const int convergence_width = fugacity_width + 7;
            OpmLog::debug(fmt::format("{:>10}{:>{}}{:>{}}",
                                      "Iteration",
                                      "fL/fV",
                                      fugacity_width,
                                      "norm2(update-1)",
                                      convergence_width));
        }
        //
        // Successive substitution loop
        //
        for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
            if (!(Opm::getValue(z[compIdx]) > 0.)) {
                K[compIdx] = 1.;
            }
        }
        std::string rejection;
        Scalar previous_residual = 0.;
        // The last three plain steps in ln K, newest first, and the plain
        // point to return to when an extrapolation does not lower the Gibbs
        // energy.
        using FieldType = typename ComponentVector::field_type;
        std::array<ComponentVector, 3> steps{};
        int plain_steps = 0;
        bool extrapolated = false;
        ComponentVector plain_K = K;
        FieldType plain_L = L;
        FieldType gibbs_before = 0.;
        for (int iteration = 0; iteration < max_iterations; ++iteration) {
            OPM_FLASH_COUNT(ssiIterations);
            // Compute (normalized) liquid and vapor mole fractions
            computeLiquidVapor_(fluid_state, L, K, z);

            // Calculate fugacity coefficient
            using ParamCache = typename FluidSystem::template ParameterCache<typename FlashFluidState::ValueType>;
            ParamCache paramCache(eosRegionIdx);
            for (int phaseIdx=0; phaseIdx<numMisciblePhases; ++phaseIdx){
                paramCache.updatePhase(fluid_state, phaseIdx);
                for (int compIdx=0; compIdx<numComponents; ++compIdx){
                    const auto fugacity_coefficient = FluidSystem::fugacityCoefficient(
                        fluid_state, paramCache, phaseIdx, compIdx);
                    fluid_state.setFugacityCoefficient(phaseIdx, compIdx, fugacity_coefficient);
                }
            }

            // Calculate fugacity ratio
            ComponentVector fugacity_ratio;
            ComponentVector substitution_residual;
            ComponentVector next_K;
            const bool at_endpoint = L == 0 || L == 1;
            for (int compIdx=0; compIdx<numComponents; ++compIdx){
                if (!(Opm::getValue(z[compIdx]) > 0.)) {
                    fugacity_ratio[compIdx] = 1.;
                    substitution_residual[compIdx] = 0.;
                    next_K[compIdx] = 1.;
                    continue;
                }
                fugacity_ratio[compIdx] = fluid_state.fugacity(oilPhaseIdx, compIdx)
                    / fluid_state.fugacity(gasPhaseIdx, compIdx);
                if (at_endpoint) {
                    // Normalising the absent phase breaks y_i = K_i*x_i.
                    // Update from the coefficients themselves so the trial
                    // converges without an arbitrary scale factor in K.
                    next_K[compIdx] = fluid_state.fugacityCoefficient(oilPhaseIdx, compIdx)
                        * fluid_state.pressure(oilPhaseIdx)
                        / (fluid_state.fugacityCoefficient(gasPhaseIdx, compIdx)
                           * fluid_state.pressure(gasPhaseIdx));
                    substitution_residual[compIdx] = next_K[compIdx] / K[compIdx] - 1.0;
                } else {
                    next_K[compIdx] = K[compIdx] * fugacity_ratio[compIdx];
                    substitution_residual[compIdx] = fugacity_ratio[compIdx] - 1.0;
                }
            }

            // Print iteration info
            if (verbosity >= 2) {
                constexpr int precision = 5;
                constexpr int fugacity_width = precision + 3;
                constexpr int convergence_width = precision + 9;
                OpmLog::debug(fmt::format("{:>5}{:>{}.{}f}{:>{}.{}e}",
                                          iteration,
                                          fmt::join(fugacity_ratio, " "),
                                          fugacity_width,
                                          precision,
                                          substitution_residual.two_norm(),
                                          convergence_width,
                                          precision));
            }

            const bool split_is_interior = L > 0 && L < 1;
            const FieldType gibbs = extrapolate && split_is_interior
                ? splitGibbsEnergy_(fluid_state, L, z)
                : FieldType{0.};
            if (extrapolated) {
                extrapolated = false;
                if (!(split_is_interior && gibbs < gibbs_before)) {
                    // Continue from the plain step instead.
                    K = plain_K;
                    L = plain_L;
                    plain_steps = 0;
                    continue;
                }
            }

            // Check convergence
            if (substitution_residual.two_norm() < flash_tolerance) {
                // Print info
                if (verbosity >= 1) {
                    std::vector<typename ComponentVector::field_type> liquid_composition(
                        numComponents),
                        vapour_composition(numComponents);
                    for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
                        liquid_composition[compIdx]
                            = fluid_state.moleFraction(oilPhaseIdx, compIdx);
                        vapour_composition[compIdx]
                            = fluid_state.moleFraction(gasPhaseIdx, compIdx);
                    }
                    OpmLog::debug(fmt::format("Solution converged to the following result :\n"
                                              "x = [{}]\n"
                                              "y = [{}]\n"
                                              "K = [{}]\n"
                                              "L = {}",
                                              fmt::join(liquid_composition, " "),
                                              fmt::join(vapour_composition, " "),
                                              fmt::join(K, " "),
                                              L));
                }
                return true;
            }
            //  If convergence is not met, K is updated in a successive substitution manner
            else {
                // Accept the new K only with its phase split, so a rejected
                // iterate leaves the last consistent K and L for the caller.
                try {
                    L = RachfordRice::solve(next_K, z, 0);
                }
                catch (const NumericalProblem& error) {
                    rejection = fmt::format("Rachford-Rice rejected successive substitution "
                                            "iterate {}: {}",
                                            iteration,
                                            error.what());
                    break;
                }
                if (extrapolate) {
                    ComponentVector step(0.);
                    for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
                        step[compIdx] = log(fugacity_ratio[compIdx]);
                    }
                    steps = {step, steps[0], steps[1]};
                    plain_steps = split_is_interior ? plain_steps + 1 : 0;
                }
                K = next_K;

                // The hand-over to Newton, see substitutionStepsBeforeNewton.
                if (run_newton_afterwards) {
                    const Scalar residual = Opm::getValue(substitution_residual.two_norm());
                    // The prediction decides from substitutionStepsBeforeNewton
                    // steps on; before, its logarithms are not needed.
                    if (iteration + 1 >= substitutionStepsBeforeNewton) {
                        const Scalar rate
                            = iteration > 0 ? residual / previous_residual : Scalar{1.};
                        const Scalar predicted_steps = rate > 0. && rate < 1.
                            ? std::log(flash_tolerance / residual) / std::log(rate)
                            : std::numeric_limits<Scalar>::infinity();
                        if (!(predicted_steps <= maxPredictedSubstitutionSteps)) {
                            break;
                        }
                    }
                    previous_residual = residual;
                }
                ComponentVector extrapolation;
                if (extrapolate && split_is_interior
                    && plain_steps >= substitutionAccelerationInterval
                    && extrapolateSubstitution_(steps, extrapolation)) {
                    plain_K = K;
                    plain_L = L;
                    gibbs_before = gibbs;
                    for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
                        K[compIdx] *= exp(extrapolation[compIdx]);
                    }
                    try {
                        L = RachfordRice::solve(K, z, 0);
                        extrapolated = true;
                    }
                    catch (const NumericalProblem&) {
                        K = plain_K;
                        L = plain_L;
                    }
                    plain_steps = 0;
                }
            }
        }
        // did not get converged. check whether we will do more newton later afterward
        {
            const std::string message = !rejection.empty()
                ? rejection
                : fmt::format("Successive substitution composition update did not "
                              "converge within {} iterations.",
                              max_iterations);
            // At an endpoint the caller could only continue substitution from
            // this K, which would reject the same iterate again.
            const bool rejected_at_endpoint = !rejection.empty() && (L == 0 || L == 1);
            if (!run_newton_afterwards || rejected_at_endpoint) {
                OPM_THROW_NOLOG(NumericalProblem, message);
            } else if (verbosity > 0) {
                OpmLog::debug(message);
            }
        }

        return false;
    }

};//end PTFlash

} // namespace Opm

#endif // OPM_PT_FLASH_HPP
