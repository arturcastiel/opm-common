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
#include <opm/material/constraintsolvers/PTFlashApproximations.hpp>
#include <opm/material/constraintsolvers/PTFlashMethod.hpp>
#include <opm/material/constraintsolvers/PTFlashTable.hpp>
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
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <iostream>
#include <limits>
#include <numeric>
#include <optional>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <unordered_map>
#include <vector>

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
    // The stability bypass of single-phase states, see stabilityBypass_():
    // the windows in composition and relative pressure (b / tolerance) and in
    // temperature (b times the temperature window, in K), with b the
    // critical distance of the reference state, and the number of reference
    // states each thread remembers. MultiComponentFlash.jl uses 10 and 10;
    // these are the widest windows that changed no phase state on the
    // benchmark maps of an earlier study (10 and 10 changed 44 states).
    static constexpr Scalar stabilityBypassTolerance = 100;
    static constexpr Scalar stabilityBypassTemperatureWindow = 0.3;
    static constexpr std::size_t stabilityMemorySize = std::size_t{1} << 16;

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

        // In-situ adaptive tabulation (optional, approximate): a state inside
        // the trust region of a record is answered from its prediction.
        std::optional<IsatQuery> isat_query;
        if constexpr (!isThermal) {
            if (PTFlashApproximations::get().isatTolerance > 0.
                && scalar_state.pressure(oilPhaseIdx) == scalar_state.pressure(gasPhaseIdx)) {
                isat_query = isatQuery_(scalar_state);
                if (isatRetrieve_(*isat_query, scalar_state, fluid_state, eosRegionIdx, verbosity)) {
                    return false;
                }
            }
        }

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

        if (isat_query && !is_single_phase) {
            isatRecord_(*isat_query, scalar_state, fluid_state, eosRegionIdx, newton_jacobian);
        }
        else {
            updateDerivatives_(scalar_state, fluid_state, eosRegionIdx, is_single_phase,
                               newton_jacobian);
        }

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

    //! A single-phase state whose stability test found both trial phases
    //! collapsing onto the feed, see stabilityBypass_().
    struct StabilityReference
    {
        std::array<Scalar, numComponents> ratios{}; //!< the incoming ratios, its key
        std::array<Scalar, numComponents> composition{};
        Scalar pressure = 0.0;
        Scalar temperature = 0.0;
        //! See criticalDistance_(); NaN until a bypass needs it, 0 for no reference.
        Scalar critical_distance = 0.0;
    };

    //! The reference states of one thread, in slots chosen by the incoming
    //! ratios, and what the bypass did.
    struct StabilityMemory
    {
        std::vector<StabilityReference> references
            = std::vector<StabilityReference>(stabilityMemorySize);
        //! States without a split (L outside (0, 1)) that looked for a
        //! reference, those of them single-phase without a stability test,
        //! and the references stored.
        long checks = 0;
        long hits = 0;
        long remembered = 0;

        StabilityMemory() = default;
        StabilityMemory(const StabilityMemory&) = delete;
        StabilityMemory& operator=(const StabilityMemory&) = delete;

        ~StabilityMemory()
        {
            if (PTFlashApproximations::get().printStatistics && checks > 0) {
                std::cerr << "BYPASS components " << numComponents << " checks " << checks
                          << " hits " << hits << " remembered " << remembered << std::endl;
            }
        }
    };

    static StabilityMemory& stabilityMemory_()
    {
        thread_local StabilityMemory memory;
        return memory;
    }

    //! flash_solve_scalar(), also returning the composition Jacobian when
    //! Newton finished the split.
    template <typename FluidState>
    static ScalarFlashResult flashScalar_(FluidState& fluid_state,
                                          PTFlashMethod twoPhaseMethod,
                                          const Scalar flash_tolerance,
                                          const unsigned eosRegionIdx,
                                          const int verbosity)
    {
        const auto& approximations = PTFlashApproximations::get();
        // The vertex flashes of the table use neither the table nor the bypass.
        const bool building_table = approximations.table != PTFlashTableMode::Off
            && FlashTable::get().building();
        if constexpr (std::is_same_v<typename FluidState::ValueType, Scalar>) {
            // Plain Newton has no globalisation for a start that is not the
            // stability test's, so it keeps the flash without the table. A
            // split from an earlier flash keeps its own ratios unless asked.
            if (approximations.table != PTFlashTableMode::Off
                && twoPhaseMethod != PTFlashMethod::Newton && !building_table
                && (approximations.warmStartFromTable
                    || !(fluid_state.L() > 0. && fluid_state.L() < 1.))) {
                if (auto result = flashFromTable_(fluid_state, twoPhaseMethod, flash_tolerance,
                                                  eosRegionIdx, verbosity)) {
                    return *result;
                }
            }
        }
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
        // With the stability bypass (optional, approximate), a single-phase
        // state close to a reference state whose stability test was decisive
        // stays single-phase without a test. The reference is found by the
        // incoming ratios; a split from an earlier flash does not touch it.
        StabilityMemory* stability_memory
            = approximations.stabilityBypass && is_cold_start && !building_table
            ? &stabilityMemory_() : nullptr;
        StabilityReference* stability_reference = stability_memory
            ? &stability_memory->references[referenceSlot_(K_scalar)] : nullptr;
        const auto incoming_K = K_scalar;
        const bool stability_bypassed = stability_reference
            && stabilityBypass_(*stability_reference, K_scalar, L_scalar, fluid_state, z_scalar,
                                eosRegionIdx);
        if (stability_memory) {
            ++stability_memory->checks;
            stability_memory->hits += stability_bypassed;
        }
        // A cold start first tries the split itself; one that lowers the
        // Gibbs energy below the feed's makes the stability test unnecessary.
        // It leaves the feed on both cubic roots for the stability test.
        std::optional<RootCoefficients> feed_coefficients;
        const bool split_from_flash_first = is_cold_start && !stability_bypassed
            && flashFirst_(K_scalar, L_scalar, newton_jacobian, fluid_state, z_scalar,
                           twoPhaseMethod, flash_tolerance, eosRegionIdx, verbosity,
                           feed_coefficients);
        const RootCoefficients* feed_on_roots
            = feed_coefficients ? &*feed_coefficients : nullptr;
        bool both_trials_trivial = false;
        if (is_cold_start && !stability_bypassed && !split_from_flash_first) {
            if (verbosity >= 1) {
                OpmLog::debug("Perform stability test (L <= 0 or L >= 1)!");
            }
            phaseStabilityTest_(is_single_phase, K_scalar, fluid_state, z_scalar, eosRegionIdx,
                                verbosity, feed_on_roots,
                                stability_reference ? &both_trials_trivial : nullptr);
        }
        if (stability_bypassed) {
            is_single_phase = true;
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
        if (stability_reference && !stability_bypassed) {
            if (is_single_phase && both_trials_trivial && !is_negative_flash) {
                rememberReference_(*stability_reference, incoming_K, fluid_state, z_scalar);
                ++stability_memory->remembered;
            }
            else if (stability_reference->critical_distance != 0.) {
                // Any other outcome leaves no reference for the incoming ratios.
                *stability_reference = StabilityReference{};
            }
        }
        fluid_state.setLvalue(L_scalar);
        return {is_single_phase, newton_jacobian};
    }

    //! ISAT: the record axes ln p, T and every mole fraction; the state
    //! variables of a sensitivity p_o, p_g, T and every mole fraction.
    static constexpr int numIsatAxes = numComponents + 2;
    static constexpr std::size_t numIsatStates = 3 + numComponents;
    using IsatSensitivity = Dune::FieldMatrix<Scalar, numFlashUnknowns, numIsatStates>;

    //! ISAT: one tabulated two-phase answer, the gradient of its ln K, its
    //! sensitivities (dF/du)^-1 dF/ds and its trust region, a box of
    //! half-widths radius around theta.
    struct IsatRecord
    {
        std::array<Scalar, numIsatAxes> theta{};
        std::array<Scalar, numIsatAxes> radius{};
        std::array<Scalar, numComponents> ln_K{};
        std::array<std::array<Scalar, numIsatAxes>, numComponents> ln_K_gradient{};
        IsatSensitivity sensitivity;
    };

    //! ISAT: the records of one thread, indexed by a lattice of cells.
    struct IsatTable
    {
        std::vector<IsatRecord> records;
        std::unordered_map<std::uint64_t, std::vector<std::uint32_t>> cells;
        //! The fluid and region of the records, see PTFlashTable::fingerprint().
        std::uint64_t fingerprint = 0;
        long queries = 0;
        long retrieved = 0;
        long grown = 0;
        long added = 0;
        long cleared = 0;

        IsatTable() = default;
        IsatTable(const IsatTable&) = delete;
        IsatTable& operator=(const IsatTable&) = delete;

        ~IsatTable()
        {
            if (PTFlashApproximations::get().printStatistics && queries > 0) {
                std::cerr << "ISAT components " << numComponents << " queries " << queries
                          << " retrieved " << retrieved << " grown " << grown << " added "
                          << added << " cleared " << cleared << " records " << records.size()
                          << std::endl;
            }
        }
    };

    static IsatTable& isatTable_()
    {
        thread_local IsatTable table;
        return table;
    }

    //! ISAT: a query, with the record nearest to it that does not hold it.
    struct IsatQuery
    {
        std::array<Scalar, numIsatAxes> theta{};
        std::array<std::int64_t, 2> cell{};
        int nearest = -1;
    };

    //! ISAT: the widths of the index cells and the largest half-widths of a
    //! trust region: 0.02 in ln p, 1 K, 0.02 in each mole fraction.
    static Scalar isatCellWidth_(const int axis)
    {
        return axis == 1 ? 1.0 : 0.02;
    }

    //! ISAT: the records are indexed by their cell in (ln p, T). A trust
    //! region is at most one cell wide, so the records that can hold a
    //! query are in its cell and the eight around it.
    static std::uint64_t isatCellKey_(const std::int64_t pressure_cell,
                                      const std::int64_t temperature_cell)
    {
        return (static_cast<std::uint64_t>(pressure_cell) << 32)
            ^ (static_cast<std::uint64_t>(temperature_cell) & 0xffffffffULL);
    }

    template <class FlashFluidStateScalar>
    static IsatQuery isatQuery_(const FlashFluidStateScalar& state)
    {
        IsatQuery query;
        query.theta[0] = std::log(state.pressure(oilPhaseIdx));
        query.theta[1] = state.temperature(0);
        for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
            query.theta[2 + compIdx] = state.moleFraction(compIdx);
        }
        for (int axis = 0; axis < 2; ++axis) {
            query.cell[axis]
                = static_cast<std::int64_t>(std::floor(query.theta[axis] / isatCellWidth_(axis)));
        }
        return query;
    }

    //! ISAT: the linear prediction of ln K of a record at a query.
    static std::array<Scalar, numComponents> isatPrediction_(const IsatRecord& record,
                                                             const IsatQuery& query)
    {
        std::array<Scalar, numComponents> ln_K = record.ln_K;
        for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
            for (int axis = 0; axis < numIsatAxes; ++axis) {
                ln_K[compIdx] += record.ln_K_gradient[compIdx][axis]
                    * (query.theta[axis] - record.theta[axis]);
            }
        }
        return ln_K;
    }

    /*!
     * \brief The answer a record predicts at a query: Rachford-Rice on the
     *        linear prediction of ln K at the query's composition.
     *
     * \return false where that has no interior root
     */
    template <class FlashFluidStateScalar>
    static bool isatAnswer_(const IsatRecord& record, const IsatQuery& query,
                            FlashFluidStateScalar& answer)
    {
        using ScalarVector = Dune::FieldVector<Scalar, numComponents>;
        const auto ln_K = isatPrediction_(record, query);
        ScalarVector K, z;
        for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
            K[compIdx] = std::exp(ln_K[compIdx]);
            z[compIdx] = answer.moleFraction(compIdx);
        }
        Scalar L = 0.;
        try {
            L = RachfordRice::solve(K, z, 0);
        }
        catch (const NumericalProblem&) {
            return false;
        }
        if (!(L > 0. && L < 1.)) {
            return false;
        }
        computeLiquidVapor_(answer, L, K, z);
        answer.setLvalue(L);
        return true;
    }

    /*!
     * \brief The caller's phase compositions and liquid fraction with their
     *        derivatives from the sensitivities S = (dF/du)^-1 dF/ds of
     *        s = (p_o, p_g, T, z): du/ds = -S composed with the caller's
     *        derivatives of s, as updateDerivativesTwoPhase_() (the
     *        temperature only for a thermal flash).
     */
    template <class FlashFluidStateScalar, class FluidState>
    static void isatApply_(const IsatSensitivity& sensitivity,
                           const FlashFluidStateScalar& values,
                           FluidState& fluid_state)
    {
        using InputEval = typename FluidState::ValueType;
        const auto& oil_pressure = fluid_state.pressure(FluidSystem::oilPhaseIdx);
        const auto& gas_pressure = fluid_state.pressure(FluidSystem::gasPhaseIdx);
        [[maybe_unused]] const auto& input_temperature = fluid_state.temperature(0);
        std::array<InputEval, numComponents> z;
        for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
            z[compIdx] = fluid_state.moleFraction(compIdx);
        }
        const auto with_derivatives = [&](const Scalar value, const unsigned unknown_idx) {
            const auto& row = sensitivity[unknown_idx];
            InputEval result = value;
            if constexpr (!std::is_same_v<InputEval, Scalar>) {
                for (unsigned idx = 0; idx < InputEval::numVars; ++idx) {
                    double derivative = row[0] * oil_pressure.derivative(idx)
                        + row[1] * gas_pressure.derivative(idx);
                    if constexpr (isThermal) {
                        derivative += row[2] * input_temperature.derivative(idx);
                    }
                    for (unsigned cIdx = 0; cIdx < numComponents; ++cIdx) {
                        derivative += row[3 + cIdx] * z[cIdx].derivative(idx);
                    }
                    result.setDerivative(idx, -derivative);
                }
            }
            return result;
        };
        for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
            fluid_state.setMoleFraction(oilPhaseIdx, compIdx,
                with_derivatives(values.moleFraction(oilPhaseIdx, compIdx), compIdx));
            fluid_state.setMoleFraction(gasPhaseIdx, compIdx,
                with_derivatives(values.moleFraction(gasPhaseIdx, compIdx), compIdx + numComponents));
            const Scalar x = values.moleFraction(oilPhaseIdx, compIdx);
            if (x > 0) {
                fluid_state.setKvalue(compIdx, values.moleFraction(gasPhaseIdx, compIdx) / x);
            }
        }
        fluid_state.setLvalue(with_derivatives(values.L(), 2 * numComponents));
    }

    /*!
     * \brief In-situ adaptive tabulation (Pope 1997), the retrieval: a query
     *        inside the trust region of a record gets Rachford-Rice on the
     *        record's linear prediction of ln K at its own composition, and
     *        the derivatives of the record.
     *
     * Otherwise the query remembers the nearest record of its index cell,
     * for isatRecord_() to grow or to add one.
     *
     * \return whether the query was answered
     */
    template <class FlashFluidStateScalar, class FluidState>
    static bool isatRetrieve_(IsatQuery& query,
                              const FlashFluidStateScalar& scalar_state,
                              FluidState& fluid_state,
                              const unsigned eosRegionIdx,
                              const int verbosity)
    {
        auto& table = isatTable_();
        ++table.queries;
        // Records hold for one fluid and EOS region: another empties the table.
        const std::uint64_t fingerprint = FlashTable::fingerprint(eosRegionIdx);
        if (fingerprint != table.fingerprint) {
            table.records.clear();
            table.cells.clear();
            table.fingerprint = fingerprint;
        }
        Scalar nearest_distance = std::numeric_limits<Scalar>::infinity();
        for (int neighbour = 0; neighbour < 9; ++neighbour) {
        const auto cell = table.cells.find(isatCellKey_(query.cell[0] + neighbour / 3 - 1,
                                                        query.cell[1] + neighbour % 3 - 1));
        if (cell == table.cells.end()) {
            continue;
        }
        for (const std::uint32_t index : cell->second) {
            const IsatRecord& record = table.records[index];
            Scalar distance = 0.;
            for (int axis = 0; axis < numIsatAxes; ++axis) {
                const Scalar offset = std::abs(query.theta[axis] - record.theta[axis]);
                if (offset > 0.) {
                    distance = std::max(distance, record.radius[axis] > 0.
                        ? offset / record.radius[axis] : std::numeric_limits<Scalar>::infinity());
                }
            }
            if (distance <= 1.) {
                FlashFluidStateScalar answer = scalar_state;
                if (!isatAnswer_(record, query, answer)) {
                    continue;
                }
                isatApply_(record.sensitivity, answer, fluid_state);
                ++table.retrieved;
                OPM_FLASH_COUNT(cacheHits);
                return true;
            }
            if (distance < nearest_distance) {
                nearest_distance = distance;
                query.nearest = static_cast<int>(index);
            }
        }
        }
        return false;
    }

    /*!
     * \brief ISAT, after a two-phase flash of a query it could not answer:
     *        the derivatives of the answer, then either the trust region of
     *        the nearest record grows to hold the query, where the answer it
     *        predicts there (L, x and y) is within the tolerance of the
     *        flash's, or the answer becomes a record.
     *
     * The test is on the answer, not on ln K: near a critical point, with K
     * close to one, a small error of ln K is a large error of L.
     */
    template <class FlashFluidStateScalar, class FluidState>
    static void isatRecord_(const IsatQuery& query,
                            const FlashFluidStateScalar& scalar_state,
                            FluidState& fluid_state,
                            const unsigned eosRegionIdx,
                            const std::optional<NewtonJacobian>& newton_jacobian)
    {
        const auto& settings = PTFlashApproximations::get();
        const IsatSensitivity sensitivity
            = isatSensitivity_(scalar_state, eosRegionIdx, newton_jacobian);
        isatApply_(sensitivity, scalar_state, fluid_state);

        std::array<Scalar, numComponents> ln_K;
        for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
            const Scalar x = scalar_state.moleFraction(oilPhaseIdx, compIdx);
            const Scalar y = scalar_state.moleFraction(gasPhaseIdx, compIdx);
            if (!(x > 0.) || !(y > 0.)) {
                return;
            }
            ln_K[compIdx] = std::log(y / x);
        }
        auto& table = isatTable_();
        if (query.nearest >= 0) {
            IsatRecord& record = table.records[query.nearest];
            FlashFluidStateScalar predicted = scalar_state;
            Scalar error = std::numeric_limits<Scalar>::infinity();
            if (isatAnswer_(record, query, predicted)) {
                error = std::abs(predicted.L() - scalar_state.L());
                for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
                    for (const int phaseIdx : {static_cast<int>(oilPhaseIdx), static_cast<int>(gasPhaseIdx)}) {
                        error = std::max(error, std::abs(predicted.moleFraction(phaseIdx, compIdx)
                                                         - scalar_state.moleFraction(phaseIdx, compIdx)));
                    }
                }
            }
            if (error <= settings.isatTolerance) {
                for (int axis = 0; axis < numIsatAxes; ++axis) {
                    record.radius[axis] = std::min(
                        std::max(record.radius[axis], std::abs(query.theta[axis] - record.theta[axis])),
                        isatCellWidth_(axis));
                }
                ++table.grown;
                return;
            }
        }
        if (table.records.size() >= static_cast<std::size_t>(settings.isatRecords)) {
            table.records.clear();
            table.cells.clear();
            ++table.cleared;
        }
        IsatRecord record;
        record.theta = query.theta;
        record.ln_K = ln_K;
        record.sensitivity = sensitivity;
        const Scalar pressure = scalar_state.pressure(oilPhaseIdx);
        for (int axis = 0; axis < numIsatAxes; ++axis) {
            record.radius[axis] = settings.isatInitial * isatCellWidth_(axis);
        }
        // d ln K_i / ds = (dy_i / ds) / y_i - (dx_i / ds) / x_i with du/ds = -S;
        // d / d ln p = p (d / dp_o + d / dp_g).
        for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
            const Scalar x = scalar_state.moleFraction(oilPhaseIdx, compIdx);
            const Scalar y = scalar_state.moleFraction(gasPhaseIdx, compIdx);
            const auto gradient = [&](const unsigned state_idx) {
                return -sensitivity[numComponents + compIdx][state_idx] / y
                    + sensitivity[compIdx][state_idx] / x;
            };
            record.ln_K_gradient[compIdx][0] = pressure * (gradient(0) + gradient(1));
            record.ln_K_gradient[compIdx][1] = gradient(2);
            for (int otherIdx = 0; otherIdx < numComponents; ++otherIdx) {
                record.ln_K_gradient[compIdx][2 + otherIdx] = gradient(3 + otherIdx);
            }
        }
        table.cells[isatCellKey_(query.cell[0], query.cell[1])].push_back(
            static_cast<std::uint32_t>(table.records.size()));
        table.records.push_back(record);
        ++table.added;
    }

    /*!
     * \brief The sensitivities S = (dF/du)^-1 dF/ds of a converged two-phase
     *        split in s = (p_o, p_g, T, z), as updateDerivativesTwoPhase_()
     *        with the temperature always a state variable.
     */
    template <class FlashFluidStateScalar>
    static IsatSensitivity isatSensitivity_(const FlashFluidStateScalar& fluid_state_scalar,
                                            const unsigned eosRegionIdx,
                                            const std::optional<NewtonJacobian>& newton_jacobian)
    {
        constexpr std::size_t num_equations = numFlashUnknowns;
        constexpr std::size_t num_state_variables = numIsatStates;
        using StateEval = Opm::DenseAd::Evaluation<double, num_state_variables>;
        using StateComponentVector = Dune::FieldVector<StateEval, numComponents>;
        using StateFluidState = Opm::CompositionalFluidState<StateEval, FluidSystem>;
        StateFluidState state;
        StateComponentVector composition;
        state.setPressure(oilPhaseIdx, StateEval(fluid_state_scalar.pressure(oilPhaseIdx), 0));
        state.setPressure(gasPhaseIdx, StateEval(fluid_state_scalar.pressure(gasPhaseIdx), 1));
        state.setTemperature(StateEval(fluid_state_scalar.temperature(0), 2));
        for (unsigned idx = 0; idx < numComponents; ++idx) {
            composition[idx] = StateEval(fluid_state_scalar.moleFraction(idx), 3 + idx);
            state.setMoleFraction(oilPhaseIdx, idx, fluid_state_scalar.moleFraction(oilPhaseIdx, idx));
            state.setMoleFraction(gasPhaseIdx, idx, fluid_state_scalar.moleFraction(gasPhaseIdx, idx));
            state.setKvalue(idx, fluid_state_scalar.K(idx));
        }
        state.setLvalue(fluid_state_scalar.L());
        using StateParamCache = typename FluidSystem::template ParameterCache<StateEval>;
        StateParamCache param_cache(eosRegionIdx);
        for (unsigned phase_idx = 0; phase_idx < numMisciblePhases; ++phase_idx) {
            param_cache.updatePhase(state, phase_idx);
            for (unsigned comp_idx = 0; comp_idx < numComponents; ++comp_idx) {
                state.setFugacityCoefficient(phase_idx, comp_idx,
                    FluidSystem::fugacityCoefficient(state, param_cache, phase_idx, comp_idx));
            }
        }
        IsatSensitivity state_jacobian;
        Dune::FieldVector<Scalar, num_equations> state_residual;
        assembleNewton_<StateFluidState, StateComponentVector, num_state_variables, num_equations>(
            state, composition, state_jacobian, state_residual);
        using UnknownJacobian = Dune::FieldMatrix<Scalar, num_equations, numFlashUnknowns>;
        UnknownJacobian unknown_jacobian
            = (newton_jacobian && newton_jacobian->state == jacobianState_(fluid_state_scalar))
            ? newton_jacobian->jacobian
            : compositionJacobian_(fluid_state_scalar, eosRegionIdx);
        unknown_jacobian.invert();
        state_jacobian.template leftmultiply<UnknownJacobian>(unknown_jacobian);
        return state_jacobian;
    }

    using FlashTable = PTFlashTable<Scalar, FluidSystem>;

    /*!
     * \brief The flash through the table of PTFlashTable.hpp (optional), or
     *        nothing when the flash without the table has to answer.
     *
     * Exact: in an all-two-phase cell the split starts from the interpolated
     * K without a stability test, and is kept only if it converges to a
     * distinct split with 0 < L < 1; otherwise the state is restored.
     * Skip: as Exact, and an all-single-phase cell answers single-phase with
     * Li's label, without a stability test.
     * Approximate: Rachford-Rice on the interpolated K in an all-two-phase
     * cell, single-phase in an all-single-phase cell; no iteration. With an
     * acceptance tolerance, a two-phase answer is kept only if its largest
     * |ln(f_L / f_V)| is below it, and is otherwise converged as in the
     * exact mode.
     *
     * A boundary cell (negative-flash vertices) gives L from Rachford-Rice
     * on the interpolated K at the state's composition. Inside (0, 1), the
     * split starts there without a stability test, and is kept only if it
     * converges to a distinct interior split whose Gibbs energy is below the
     * feed's, which proves the feed unstable (see splitBelowFeed_()). Beyond
     * the margin of PTFlashApproximations, outside the exact mode, the state
     * is single-phase without a stability test.
     */
    template <typename FluidState>
    static std::optional<ScalarFlashResult> flashFromTable_(FluidState& fluid_state,
                                                            PTFlashMethod twoPhaseMethod,
                                                            const Scalar flash_tolerance,
                                                            const unsigned eosRegionIdx,
                                                            const int verbosity)
    {
        using ScalarVector = Dune::FieldVector<Scalar, numComponents>;
        using TablePhase = typename FlashTable::Phase;
        const auto& settings = PTFlashApproximations::get();
        const bool exact = settings.table == PTFlashTableMode::Exact;
        // Only the approximate mode answers from the interpolated split.
        const bool interpolated = settings.table == PTFlashTableMode::Approximate;
        auto& table = FlashTable::get();
        ScalarVector z_scalar;
        for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
            z_scalar[compIdx] = fluid_state.moleFraction(compIdx);
        }
        table.prepare(FlashTable::fingerprint(eosRegionIdx), z_scalar);
        typename FlashTable::Location location;
        if (!table.locate(fluid_state.pressure(oilPhaseIdx), fluid_state.temperature(0), z_scalar,
                          location)) {
            return std::nullopt;
        }
        const auto vertex_flash = [&](Scalar p, Scalar T, const auto& z) {
            return vertexFlash_(p, T, z, flash_tolerance, eosRegionIdx);
        };
        const auto negative_flash = [&](Scalar p, Scalar T, const auto& z, const auto& seed_ln_K,
                                        Scalar& L, auto& vertex_ln_K) {
            return vertexNegativeFlash_(p, T, z, seed_ln_K, flash_tolerance, eosRegionIdx, L,
                                        vertex_ln_K);
        };
        const auto useful = [exact](TablePhase phase) {
            return phase == TablePhase::TwoPhase || !exact;
        };
        std::array<Scalar, numComponents> ln_K;
        const TablePhase phase
            = table.evaluate(location, vertex_flash, negative_flash, useful, ln_K);
        using Outcome = typename FlashTable::Outcome;
        // A two-phase answer hands its ratios on, as flashScalar_() does.
        const auto two_phase = [&fluid_state](const Scalar L_scalar,
                                              std::optional<NewtonJacobian> jacobian) {
            for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
                const Scalar x = fluid_state.moleFraction(oilPhaseIdx, compIdx);
                if (x > 0) {
                    fluid_state.setKvalue(compIdx, fluid_state.moleFraction(gasPhaseIdx, compIdx) / x);
                }
            }
            fluid_state.setLvalue(L_scalar);
            return ScalarFlashResult{false, std::move(jacobian)};
        };
        // The split from K without a stability test; kept only if it is a
        // distinct interior split (and, for a boundary cell, below the feed).
        const auto converge_split = [&](ScalarVector K_scalar, Scalar L_scalar,
                                        bool prove_unstable) -> std::optional<ScalarFlashResult> {
            try {
                auto newton_jacobian = flash_2ph(z_scalar, twoPhaseMethod, K_scalar, L_scalar,
                                                 fluid_state, flash_tolerance, eosRegionIdx,
                                                 verbosity);
                keepHeavierPhaseInOilSlot_(z_scalar, twoPhaseMethod, K_scalar, L_scalar,
                                           fluid_state, flash_tolerance, eosRegionIdx, verbosity,
                                           newton_jacobian);
                if (L_scalar > 0. && L_scalar < 1. && !phasesCoincide_(fluid_state)
                    && (!prove_unstable
                        || splitBelowFeed_(fluid_state, z_scalar, L_scalar, eosRegionIdx))) {
                    return two_phase(L_scalar, std::move(newton_jacobian));
                }
            }
            catch (const NumericalProblem&) {
            }
            catch (const Dune::FMatrixError&) {
            }
            return std::nullopt;
        };

        if (phase == TablePhase::TwoPhase) {
            ScalarVector K_scalar;
            for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
                K_scalar[compIdx] = std::exp(ln_K[compIdx]);
            }
            OPM_FLASH_COUNT(cacheHits);
            const FluidState input_state = fluid_state;
            Scalar L_scalar = 0.;
            try {
                OPM_FLASH_COUNT(rachfordRiceSolves);
                L_scalar = RachfordRice::solve(K_scalar, z_scalar, verbosity);
            }
            catch (const NumericalProblem&) {
                table.note(Outcome::Flash);
                return std::nullopt;
            }
            if (interpolated && L_scalar > 0. && L_scalar < 1.) {
                // Mass balance holds exactly, equal fugacities to the
                // interpolation error of ln K.
                computeLiquidVapor_(fluid_state, L_scalar, K_scalar, z_scalar);
                if (!(settings.acceptance > 0.)
                    || fugacityResidual_(fluid_state, z_scalar, eosRegionIdx) < settings.acceptance) {
                    table.note(Outcome::TwoPhaseStart);
                    return two_phase(L_scalar, std::nullopt);
                }
                fluid_state = input_state;
            }
            if (auto result = converge_split(K_scalar, L_scalar, /*prove_unstable=*/false)) {
                table.note(Outcome::TwoPhaseStart);
                return result;
            }
            OPM_FLASH_COUNT(splitRetries);
            table.note(Outcome::TwoPhaseRetry);
            fluid_state = input_state;
        }
        else if (!exact && (phase == TablePhase::Liquid || phase == TablePhase::Vapour)) {
            OPM_FLASH_COUNT(cacheHits);
            table.note(Outcome::SinglePhase);
            return singlePhaseFromTable_(fluid_state, z_scalar, phase == TablePhase::Liquid);
        }
        else if (phase == TablePhase::Boundary) {
            ScalarVector K_scalar;
            for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
                K_scalar[compIdx] = std::exp(ln_K[compIdx]);
            }
            Scalar L_scalar = 0.;
            try {
                OPM_FLASH_COUNT(rachfordRiceSolves);
                L_scalar = RachfordRice::solve(K_scalar, z_scalar, verbosity);
            }
            catch (const NumericalProblem&) {
                table.note(Outcome::Flash);
                return std::nullopt;
            }
            if (L_scalar > 0. && L_scalar < 1.) {
                OPM_FLASH_COUNT(cacheHits);
                const FluidState input_state = fluid_state;
                if (auto result = converge_split(K_scalar, L_scalar, /*prove_unstable=*/true)) {
                    table.note(Outcome::BoundarySplit);
                    return result;
                }
                OPM_FLASH_COUNT(splitRetries);
                table.note(Outcome::BoundaryRetry);
                fluid_state = input_state;
                return std::nullopt;
            }
            // The change of L when every ln K is off by the margin: the
            // interpolation error the single-phase verdict has to survive.
            // Near a critical point, where K is close to one, it is large.
            Scalar dh_dV = 0.;
            Scalar dh_dlnK = 0.;
            for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
                const Scalar dK = K_scalar[compIdx] - 1.;
                const Scalar denominator = 1. + (1. - L_scalar) * dK;
                dh_dV += z_scalar[compIdx] * dK * dK / (denominator * denominator);
                dh_dlnK += z_scalar[compIdx] * K_scalar[compIdx] / (denominator * denominator);
            }
            const Scalar spread = settings.margin * dh_dlnK / dh_dV;
            if (!exact && std::isfinite(spread)
                && (L_scalar + spread < 0. || L_scalar - spread > 1.)) {
                OPM_FLASH_COUNT(cacheHits);
                table.note(Outcome::BoundarySingle);
                return singlePhaseFromTable_(fluid_state, z_scalar, L_scalar > 1.);
            }
            table.note(Outcome::BoundaryBand);
            return std::nullopt;
        }
        table.note(Outcome::Flash);
        return std::nullopt;
    }

    /*!
     * \brief A single-phase answer without a stability test: the feed in
     *        both phases, the incoming ratios kept (as flashScalar_()).
     *
     * The label is the one the flash gave the vertices of the box, which may
     * come from Li's label or from the side of a negative flash, or the side
     * of the interpolated negative flash in a boundary box: Li's label at the
     * state differs from the flash's own where the flash labels by the side.
     */
    template <typename FluidState, class ComponentVector>
    static ScalarFlashResult singlePhaseFromTable_(FluidState& fluid_state,
                                                   const ComponentVector& z_scalar,
                                                   const bool liquid)
    {
        for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
            fluid_state.setMoleFraction(gasPhaseIdx, compIdx, z_scalar[compIdx]);
            fluid_state.setMoleFraction(oilPhaseIdx, compIdx, z_scalar[compIdx]);
        }
        fluid_state.setLvalue(liquid ? 1.0 : 0.0);
        return ScalarFlashResult{true, std::nullopt};
    }

    /*!
     * \brief The tangent plane of the feed's Gibbs energy on its stable root,
     *        \f$d_i = \ln z_i + \ln\varphi_i(\mathbf z)\f$, the root with the
     *        lower Gibbs energy; nothing where it is not finite.
     */
    template <class FlashFluidState, class ComponentVector>
    static std::optional<std::array<Scalar, numComponents>>
    feedTangentPlane_(const FlashFluidState& fluid_state,
                      const ComponentVector& z,
                      const unsigned eosRegionIdx)
    {
        using ParamCache = typename FluidSystem::template ParameterCache<Scalar>;
        CompositionalFluidState<Scalar, FluidSystem> feed;
        feed.setPressure(oilPhaseIdx, Opm::getValue(fluid_state.pressure(oilPhaseIdx)));
        feed.setPressure(gasPhaseIdx, Opm::getValue(fluid_state.pressure(oilPhaseIdx)));
        feed.setTemperature(Opm::getValue(fluid_state.temperature(0)));
        ParamCache param_cache(eosRegionIdx);
        std::array<std::array<Scalar, numComponents>, 2> plane{};
        std::array<Scalar, 2> gibbs{0., 0.};
        for (const int phaseIdx : {static_cast<int>(oilPhaseIdx), static_cast<int>(gasPhaseIdx)}) {
            const int root = phaseIdx == static_cast<int>(oilPhaseIdx) ? 0 : 1;
            for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
                feed.setMoleFraction(phaseIdx, compIdx, Opm::getValue(z[compIdx]));
            }
            param_cache.updatePhase(feed, phaseIdx);
            for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
                const Scalar zc = Opm::getValue(z[compIdx]);
                if (!(zc > 0.)) {
                    continue;
                }
                plane[root][compIdx] = std::log(zc * FluidSystem::fugacityCoefficient(
                                                         feed, param_cache, phaseIdx, compIdx));
                gibbs[root] += zc * plane[root][compIdx];
            }
        }
        const int stable = gibbs[1] < gibbs[0] ? 1 : 0;
        if (!std::isfinite(gibbs[stable])) {
            return std::nullopt;
        }
        return plane[stable];
    }

    /*!
     * \brief Whether a split has a lower Gibbs energy than its feed,
     *
     * \f[ L\,\mathrm{tpd}(\mathbf x) + (1 - L)\,\mathrm{tpd}(\mathbf y) <
     *     -\epsilon, \f]
     *
     * with the tangent-plane distances against the feed's stable root. Then
     * the feed is unstable, which is what the stability test would establish.
     */
    template <class FlashFluidState, class ComponentVector>
    static bool splitBelowFeed_(const FlashFluidState& fluid_state,
                                const ComponentVector& z,
                                const Scalar L,
                                const unsigned eosRegionIdx)
    {
        using ParamCache = typename FluidSystem::template ParameterCache<Scalar>;
        const auto plane = feedTangentPlane_(fluid_state, z, eosRegionIdx);
        if (!plane) {
            return false;
        }
        ParamCache param_cache(eosRegionIdx);
        std::array<Scalar, 2> distance{0., 0.};
        for (const int phaseIdx : {static_cast<int>(oilPhaseIdx), static_cast<int>(gasPhaseIdx)}) {
            param_cache.updatePhase(fluid_state, phaseIdx);
            Scalar& d = distance[phaseIdx == static_cast<int>(oilPhaseIdx) ? 0 : 1];
            for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
                const Scalar w = Opm::getValue(fluid_state.moleFraction(phaseIdx, compIdx));
                if (Opm::getValue(z[compIdx]) > 0. && w > 0.) {
                    d += w * (std::log(w * Opm::getValue(FluidSystem::fugacityCoefficient(
                                                 fluid_state, param_cache, phaseIdx, compIdx)))
                              - (*plane)[compIdx]);
                }
            }
        }
        const Scalar gibbs = L * distance[0] + (1. - L) * distance[1];
        return std::isfinite(gibbs) && gibbs < -stabilityTolerance;
    }

    /*!
     * \brief The negative flash of a single-phase table vertex: the split
     *        with L outside [0, 1] that continues the tie-lines of the
     *        two-phase region, started from ln K of a two-phase vertex next
     *        to it (substitution, then Newton).
     *
     * \return whether it converged to distinct phases with L outside [0, 1];
     *         only then are \p L and \p ln_K set
     */
    template <class Composition>
    static bool vertexNegativeFlash_(Scalar p, Scalar T, const Composition& z,
                                     const std::array<Scalar, numComponents>& seed_ln_K,
                                     const Scalar flash_tolerance,
                                     const unsigned eosRegionIdx,
                                     Scalar& L,
                                     std::array<Scalar, numComponents>& ln_K)
    {
        using ScalarVector = Dune::FieldVector<Scalar, numComponents>;
        CompositionalFluidState<Scalar, FluidSystem> state;
        state.setPressure(oilPhaseIdx, p);
        state.setPressure(gasPhaseIdx, p);
        state.setTemperature(T);
        ScalarVector z_scalar;
        ScalarVector K_scalar;
        for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
            z_scalar[compIdx] = z[compIdx];
            state.setMoleFraction(compIdx, z[compIdx]);
            K_scalar[compIdx] = std::exp(seed_ln_K[compIdx]);
        }
        try {
            OPM_FLASH_COUNT(rachfordRiceSolves);
            Scalar L_scalar = RachfordRice::solve(K_scalar, z_scalar, 0);
            if (!successiveSubstitutionComposition_(K_scalar, L_scalar, state, z_scalar,
                                                    /*run_newton_afterwards=*/true,
                                                    flash_tolerance, eosRegionIdx, 0)) {
                newtonComposition_(K_scalar, L_scalar, state, z_scalar, flash_tolerance,
                                   eosRegionIdx, 0);
            }
            if (!std::isfinite(L_scalar) || (L_scalar >= 0. && L_scalar <= 1.)
                || !phaseCompositionsArePhysical_(state) || phasesCoincide_(state)) {
                return false;
            }
            std::array<Scalar, numComponents> split_ln_K;
            for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
                const Scalar x = state.moleFraction(oilPhaseIdx, compIdx);
                const Scalar y = state.moleFraction(gasPhaseIdx, compIdx);
                if (!(x > 0.) || !(y > 0.)) {
                    return false;
                }
                split_ln_K[compIdx] = std::log(y / x);
            }
            L = L_scalar;
            ln_K = split_ln_K;
            return true;
        }
        catch (const NumericalProblem&) {
        }
        catch (const Dune::FMatrixError&) {
        }
        return false;
    }

    //! The largest |ln(f_L / f_V)| over the components present, at the phase
    //! compositions of the state.
    template <class FlashFluidState, class ComponentVector>
    static Scalar fugacityResidual_(const FlashFluidState& fluid_state,
                                    const ComponentVector& z,
                                    const unsigned eosRegionIdx)
    {
        using ParamCache = typename FluidSystem::template ParameterCache<Scalar>;
        ParamCache param_cache(eosRegionIdx);
        std::array<std::array<Scalar, numComponents>, 2> ln_phi;
        for (const int phaseIdx : {static_cast<int>(oilPhaseIdx), static_cast<int>(gasPhaseIdx)}) {
            param_cache.updatePhase(fluid_state, phaseIdx);
            for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
                ln_phi[phaseIdx == static_cast<int>(oilPhaseIdx) ? 0 : 1][compIdx] = std::log(
                    FluidSystem::fugacityCoefficient(fluid_state, param_cache, phaseIdx, compIdx));
            }
        }
        Scalar residual = 0.0;
        for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
            if (!(z[compIdx] > 0.)) {
                continue;
            }
            const Scalar x = fluid_state.moleFraction(oilPhaseIdx, compIdx);
            const Scalar y = fluid_state.moleFraction(gasPhaseIdx, compIdx);
            residual = std::max(residual,
                                std::abs(std::log(x / y) + ln_phi[0][compIdx] - ln_phi[1][compIdx]));
        }
        return std::isfinite(residual) ? residual : std::numeric_limits<Scalar>::infinity();
    }

    //! A table vertex: the flash without the table from Wilson K at (p, T, z),
    //! by substitution and Newton whatever the method of the call.
    template <class Composition>
    static typename FlashTable::Vertex vertexFlash_(Scalar p, Scalar T, const Composition& z,
                                                    const Scalar flash_tolerance,
                                                    const unsigned eosRegionIdx)
    {
        using TablePhase = typename FlashTable::Phase;
        CompositionalFluidState<Scalar, FluidSystem> state;
        state.setPressure(oilPhaseIdx, p);
        state.setPressure(gasPhaseIdx, p);
        state.setTemperature(T);
        for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
            state.setMoleFraction(compIdx, z[compIdx]);
        }
        for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
            state.setKvalue(compIdx, state.wilsonK_(compIdx, eosRegionIdx));
        }
        state.setLvalue(-1.0);
        typename FlashTable::Vertex vertex;
        try {
            const bool single_phase = flashScalar_(state, PTFlashMethod::SsiNewton, flash_tolerance,
                                                   eosRegionIdx, 0).single_phase;
            vertex.L = state.L();
            if (single_phase) {
                vertex.phase = vertex.L >= 0.5 ? TablePhase::Liquid : TablePhase::Vapour;
                return vertex;
            }
            for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
                const Scalar x = state.moleFraction(oilPhaseIdx, compIdx);
                const Scalar y = state.moleFraction(gasPhaseIdx, compIdx);
                if (!(x > 0.) || !(y > 0.)) {
                    return vertex;
                }
                vertex.lnK[compIdx] = std::log(y / x);
            }
            vertex.phase = TablePhase::TwoPhase;
        }
        catch (const std::runtime_error&) {
        }
        catch (const Dune::FMatrixError&) {
        }
        return vertex;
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
     * \brief Michelsen's critical-point distance of a reference feed,
     *
     * \f[ b = \lambda_{\min}(\mathbf B), \qquad
     *     B_{ij} = \delta_{ij} + \sqrt{z_i z_j}\,
     *              \frac{\partial \ln\varphi_i}{\partial n_j}, \f]
     *
     * the curvature of the Gibbs energy of the feed in the scaled mole
     * numbers \f$2\sqrt{n_i}\f$ on its stable root, the root with the lower
     * Gibbs energy (Michelsen 1982; as MultiComponentFlash.jl,
     * michelsen_critical_point_measure!). It is one for an ideal mixture and
     * vanishes at a critical point or on the spinodal. It is never above one:
     * by Gibbs-Duhem the Rayleigh quotient of \f$\mathbf B\f$ at
     * \f$\sqrt{\mathbf z}\f$ is one.
     */
    static Scalar criticalDistance_(const StabilityReference& reference,
                                    const unsigned eosRegionIdx)
    {
        const auto& z = reference.composition;
        // The stable root: the lower Gibbs energy sum_i z_i ln phi_i.
        int phase_idx = oilPhaseIdx;
        {
            CompositionalFluidState<Scalar, FluidSystem> state;
            state.setPressure(oilPhaseIdx, reference.pressure);
            state.setPressure(gasPhaseIdx, reference.pressure);
            state.setTemperature(reference.temperature);
            typename FluidSystem::template ParameterCache<Scalar> param_cache(eosRegionIdx);
            std::array<Scalar, 2> gibbs{0., 0.};
            for (const int phaseIdx : {static_cast<int>(oilPhaseIdx), static_cast<int>(gasPhaseIdx)}) {
                for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
                    state.setMoleFraction(phaseIdx, compIdx, z[compIdx]);
                }
                param_cache.updatePhase(state, phaseIdx);
                Scalar& g = gibbs[phaseIdx == static_cast<int>(oilPhaseIdx) ? 0 : 1];
                for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
                    if (z[compIdx] > 0.) {
                        g += z[compIdx] * std::log(FluidSystem::fugacityCoefficient(
                                 state, param_cache, phaseIdx, compIdx));
                    }
                }
            }
            if (gibbs[1] < gibbs[0]) {
                phase_idx = gasPhaseIdx;
            }
        }
        using DistanceEval = DenseAd::Evaluation<Scalar, numComponents>;
        using ParamCache = typename FluidSystem::template ParameterCache<DistanceEval>;
        CompositionalFluidState<DistanceEval, FluidSystem> state;
        state.setPressure(oilPhaseIdx, reference.pressure);
        state.setPressure(gasPhaseIdx, reference.pressure);
        state.setTemperature(reference.temperature);
        // The mole numbers n = z carry the derivatives; the phase holds n / sum(n).
        std::array<DistanceEval, numComponents> moles;
        DistanceEval total_moles = 0.;
        for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
            moles[compIdx] = DistanceEval::createVariable(z[compIdx], compIdx);
            total_moles += moles[compIdx];
        }
        for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
            state.setMoleFraction(phase_idx, compIdx, moles[compIdx] / total_moles);
        }
        ParamCache param_cache(eosRegionIdx);
        param_cache.updatePhase(state, phase_idx);
        Dune::FieldMatrix<Scalar, numComponents, numComponents> curvature(0.);
        for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
            const DistanceEval ln_phi
                = log(FluidSystem::fugacityCoefficient(state, param_cache, phase_idx, compIdx));
            for (int otherIdx = 0; otherIdx < numComponents; ++otherIdx) {
                curvature[compIdx][otherIdx]
                    = std::sqrt(z[compIdx] * z[otherIdx]) * ln_phi.derivative(otherIdx);
            }
        }
        for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
            for (int otherIdx = 0; otherIdx < compIdx; ++otherIdx) {
                const Scalar mean
                    = 0.5 * (curvature[compIdx][otherIdx] + curvature[otherIdx][compIdx]);
                curvature[compIdx][otherIdx] = mean;
                curvature[otherIdx][compIdx] = mean;
            }
            curvature[compIdx][compIdx] += 1.;
        }
        return smallestEigenvalue_(curvature);
    }

    //! The smallest eigenvalue of a small symmetric matrix, by cyclic Jacobi
    //! rotations (no LAPACK).
    template <class Matrix>
    static Scalar smallestEigenvalue_(Matrix a)
    {
        constexpr int size = Matrix::rows;
        for (int sweep = 0; sweep < 50; ++sweep) {
            Scalar off_diagonal = 0.;
            Scalar diagonal = 0.;
            for (int row = 0; row < size; ++row) {
                diagonal += a[row][row] * a[row][row];
                for (int col = row + 1; col < size; ++col) {
                    off_diagonal += a[row][col] * a[row][col];
                }
            }
            if (!(off_diagonal > 1e-30 * diagonal)) {
                break;
            }
            for (int row = 0; row < size; ++row) {
                for (int col = row + 1; col < size; ++col) {
                    if (a[row][col] == 0.) {
                        continue;
                    }
                    // The rotation that annihilates a[row][col].
                    const Scalar theta = (a[col][col] - a[row][row]) / (2. * a[row][col]);
                    const Scalar t = (theta >= 0. ? 1. : -1.)
                        / (std::abs(theta) + std::sqrt(theta * theta + 1.));
                    const Scalar c = 1. / std::sqrt(t * t + 1.);
                    const Scalar s = t * c;
                    for (int k = 0; k < size; ++k) {
                        const Scalar a_kr = a[k][row];
                        const Scalar a_kc = a[k][col];
                        a[k][row] = c * a_kr - s * a_kc;
                        a[k][col] = s * a_kr + c * a_kc;
                    }
                    for (int k = 0; k < size; ++k) {
                        const Scalar a_rk = a[row][k];
                        const Scalar a_ck = a[col][k];
                        a[row][k] = c * a_rk - s * a_ck;
                        a[col][k] = s * a_rk + c * a_ck;
                    }
                }
            }
        }
        Scalar smallest = a[0][0];
        for (int row = 1; row < size; ++row) {
            smallest = std::min(smallest, a[row][row]);
        }
        return smallest;
    }

    //! The memory slot of the incoming ratios: a hash of their bits.
    template <class ComponentVector>
    static std::size_t referenceSlot_(const ComponentVector& K)
    {
        std::uint64_t hash = 0x9e3779b97f4a7c15ULL;
        for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
            const double ratio = Opm::getValue(K[compIdx]);
            hash ^= std::bit_cast<std::uint64_t>(ratio) + 0x9e3779b97f4a7c15ULL + (hash << 6)
                + (hash >> 2);
            // The finaliser of MurmurHash3.
            hash ^= hash >> 33;
            hash *= 0xff51afd7ed558ccdULL;
            hash ^= hash >> 33;
        }
        return static_cast<std::size_t>(hash) % stabilityMemorySize;
    }

    /*!
     * \brief Remember a single-phase state whose stability test found both
     *        trial phases collapsing onto the feed, as the reference of its
     *        incoming ratios for stabilityBypass_().
     *
     * The ratios are not changed: a single-phase answer hands the incoming
     * ones back, so the next call of the same cell finds the reference.
     * States with the same ratios share a slot, and the last one stays. Its
     * critical distance is computed when a bypass first needs it.
     */
    template <class FlashFluidState, class ComponentVector>
    static void rememberReference_(StabilityReference& reference,
                                   const ComponentVector& K,
                                   const FlashFluidState& fluid_state,
                                   const ComponentVector& z)
    {
        for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
            reference.ratios[compIdx] = Opm::getValue(K[compIdx]);
            reference.composition[compIdx] = Opm::getValue(z[compIdx]);
        }
        reference.pressure = Opm::getValue(fluid_state.pressure(0));
        reference.temperature = Opm::getValue(fluid_state.temperature(0));
        reference.critical_distance = std::numeric_limits<Scalar>::quiet_NaN();
    }

    /*!
     * \brief The stability bypass of single-phase states (optional,
     *        approximate; the critical-distance test of Michelsen 1982 and
     *        Rasmussen et al. 2006, as MultiComponentFlash.jl,
     *        stability_bypass_available).
     *
     * A state that comes in single-phase (\f$L\f$ of 0 or 1) with the
     * incoming ratios of a reference state from rememberReference_() stays
     * single-phase without a stability test when, with the critical distance
     * \f$b\f$ of the reference, the tolerance \f$t\f$
     * (stabilityBypassTolerance) and the temperature window \f$w\f$
     * (stabilityBypassTemperatureWindow),
     *
     * \f[ \max_i |z_i - z_i^{\mathrm{ref}}| < b / t, \qquad
     *     |p - p^{\mathrm{ref}}| < b\,p / t, \qquad
     *     |T - T^{\mathrm{ref}}| < w\,b \text{ [K]}. \f]
     *
     * A bypass does not move the reference, so a chain of small steps cannot
     * drift away from it without a new test. A heuristic, not a proof:
     * \f$b\f$ measures the distance to the spinodal and the critical point,
     * not to the phase boundary.
     */
    template <class FlashFluidState, class ComponentVector>
    static bool stabilityBypass_(StabilityReference& reference,
                                 const ComponentVector& K,
                                 const typename FlashFluidState::ValueType& L,
                                 const FlashFluidState& fluid_state,
                                 const ComponentVector& z,
                                 const unsigned eosRegionIdx)
    {
        if (!(L == 0. || L == 1.) || reference.critical_distance == 0.) {
            return false;
        }
        for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
            if (!(reference.ratios[compIdx] == Opm::getValue(K[compIdx]))) {
                return false;
            }
        }
        const Scalar pressure = Opm::getValue(fluid_state.pressure(0));
        const Scalar temperature = Opm::getValue(fluid_state.temperature(0));
        const auto inside_window = [&](const Scalar distance) {
            if (!(std::abs(pressure - reference.pressure)
                      < distance * pressure / stabilityBypassTolerance
                  && std::abs(temperature - reference.temperature)
                      < stabilityBypassTemperatureWindow * distance)) {
                return false;
            }
            for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
                if (!(std::abs(Opm::getValue(z[compIdx]) - reference.composition[compIdx])
                      < distance / stabilityBypassTolerance)) {
                    return false;
                }
            }
            return true;
        };
        // The critical distance is at most one, so a state outside the window
        // for one needs no critical distance.
        if (!inside_window(1.0)) {
            return false;
        }
        if (std::isnan(reference.critical_distance)) {
            const Scalar distance = criticalDistance_(reference, eosRegionIdx);
            // A reference at or past the spinodal never bypasses; it stays
            // in its slot so the slot is not tested again for nothing.
            reference.critical_distance = distance > 0. ? distance : -1.;
        }
        if (!(reference.critical_distance > 0.) || !inside_window(reference.critical_distance)) {
            return false;
        }
        OPM_FLASH_COUNT(cacheHits);
        return true;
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
     * \param[out] both_trials_trivial If given, whether both trials collapsed onto the feed.
     */
    template <class FlashFluidState, class ComponentVector>
    static void phaseStabilityTest_(bool& isStable, ComponentVector& K, FlashFluidState& fluid_state, const ComponentVector& z, const unsigned eosRegionIdx, int verbosity,
                                    const RootCoefficients* feed_coefficients = nullptr,
                                    bool* both_trials_trivial = nullptr)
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
        if (both_trials_trivial != nullptr) {
            *both_trials_trivial = liquid_trial_is_trivial && vapour_trial_is_trivial;
        }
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
            converged = successiveSubstitutionComposition_(K_scalar, L_scalar, fluid_state_scalar, z_scalar, false, flash_tolerance, eosRegionIdx, verbosity);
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
                    converged = successiveSubstitutionComposition_(K_scalar, L_scalar, fluid_state_scalar, z_scalar, false, flash_tolerance, eosRegionIdx, verbosity);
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

    /*!
     * \brief Newton's method for the two-phase compositions.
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
                                   int verbosity) -> NewtonJacobian
    {
        constexpr std::size_t num_equations = numMisciblePhases * numMiscibleComponents + 1;
        constexpr std::size_t num_unknowns = numMisciblePhases * numMiscibleComponents + 1;
        using NewtonVector = Dune::FieldVector<Scalar, num_equations>;
        using NewtonMatrix = Dune::FieldMatrix<Scalar, num_equations, num_unknowns>;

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
        while (iteration < max_iterations) {
            OPM_FLASH_COUNT(newtonIterations);
            assembleNewton_<CompositionalFluidState<NewtonEval, FluidSystem>,
                            ComponentVector,
                            num_unknowns,
                            num_equations>(newton_state, z, jacobian, residual);
            if (verbosity >= 1) {
                OpmLog::debug(fmt::format(" newton residual is {}", residual.two_norm()));
            }
            converged = residual.two_norm() < tolerance;
            if (converged) {
                break;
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
     */
    template <class FlashFluidState, class ComponentVector>
    static bool successiveSubstitutionComposition_(ComponentVector& K,
                                                   typename ComponentVector::field_type& L,
                                                   FlashFluidState& fluid_state,
                                                   const ComponentVector& z,
                                                   const bool run_newton_afterwards,
                                                   const Scalar flash_tolerance,
                                                   const unsigned eosRegionIdx,
                                                   const int verbosity)
    {
        // Limit conditioning passes before Newton; standalone substitution runs longer.
        const int max_iterations = run_newton_afterwards ? 5 : 100;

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
                K = next_K;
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
