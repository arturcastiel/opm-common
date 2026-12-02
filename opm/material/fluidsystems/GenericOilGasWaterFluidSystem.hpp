// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
/*
  Copyright 2023 SINTEF Digital, Mathematics and Cybernetics.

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

#ifndef OPM_GENERIC_OIL_GAS_WATER_FLUIDSYSTEM_HPP
#define OPM_GENERIC_OIL_GAS_WATER_FLUIDSYSTEM_HPP

#include <opm/common/OpmLog/OpmLog.hpp>

#include <opm/input/eclipse/EclipseState/Compositional/CompositionalConfig.hpp>
#include <opm/input/eclipse/EclipseState/EclipseState.hpp>
#include <opm/input/eclipse/Schedule/Schedule.hpp>

#include <opm/material/Constants.hpp>
#include <opm/material/densead/Evaluation.hpp>
#include <opm/material/eos/CubicEOS.hpp>
#include <opm/material/eos/CubicEOSDerivatives.hpp>
#include <opm/material/fluidsystems/PhasePropertyDerivatives.hpp>

// deriv8 study: where the slopes of ln phi and of the phase properties come
// from. 0: the sympy-generated code (v3b); 1: the code generated from OPM's
// own C++ by genEosKernels (EosKernels.hpp); 2: automatic differentiation of
// the C++ in the phase's own mole fractions and pressure; 3: as 2 for ln phi,
// and no phase-property slopes (the flash model differentiates in the cell's
// variables, as on master).
#ifndef OPM_EOS_DERIVATIVES
#define OPM_EOS_DERIVATIVES 1
#endif
#if OPM_EOS_DERIVATIVES == 1
#include <opm/material/eos/EosKernels.hpp>
#endif
#include <opm/material/fluidsystems/blackoilpvt/WaterPvtMultiplexer.hpp>
#include <opm/material/fluidsystems/BaseFluidSystem.hpp>
#include <opm/material/fluidsystems/PTFlashParameterCache.hpp> // TODO: this is something else need to check
#include <opm/material/viscositymodels/ViscosityModels.hpp>

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>
#include <vector>

#include <fmt/format.h>

namespace Opm {

/*!
 * \ingroup FluidSystem
 *
 * \brief The parameters of a component of GenericOilGasWaterFluidSystem.
 */
template <class Scalar>
struct CompositionalComponentParam {
    std::string name;
    Scalar molar_mass; // unit: kg/mol
    Scalar critic_temp; // unit: K
    Scalar critic_pres; // unit: parscal
    Scalar critic_vol; // unit: m^3/kmol
    Scalar acentric_factor; // unit: dimension less
    Scalar volume_shift; // dimensionless SSHIFT coefficient
    // OMEGAA and OMEGAB; unset for the constants of the equation of state
    std::optional<Scalar> omega_a;
    std::optional<Scalar> omega_b;

    CompositionalComponentParam(const std::string_view name_,
                                const Scalar molar_mass_,
                                const Scalar critic_temp_,
                                const Scalar critic_pres_,
                                const Scalar critic_vol_,
                                const Scalar acentric_factor_,
                                const Scalar volume_shift_ = 0.0,
                                const std::optional<Scalar> omega_a_ = std::nullopt,
                                const std::optional<Scalar> omega_b_ = std::nullopt)
        : name(name_)
        , molar_mass(molar_mass_)
        , critic_temp(critic_temp_)
        , critic_pres(critic_pres_)
        , critic_vol(critic_vol_)
        , acentric_factor(acentric_factor_)
        , volume_shift(volume_shift_)
        , omega_a(omega_a_)
        , omega_b(omega_b_)
    {}
};

/*!
 * \ingroup FluidSystem
 *
 * \brief The fluid of one equation-of-state region of a compositional deck,
 *        as GenericOilGasWaterFluidSystem takes it.
 */
template <class Scalar>
struct CompositionalRegionParams {
    std::vector<CompositionalComponentParam<Scalar>> components;
    //! As a packed lower triangle (1,0), (2,0), (2,1), ...; empty without BIC.
    std::vector<Scalar> interaction_coefficients;
    //! The coefficients of the Lorentz-Bray-Clark viscosity correlation.
    //! The same for every region: a deck has one LBCCOEF for all of them.
    std::array<Scalar, 5> lbc_coefficients;
};

/*!
 * \ingroup FluidSystem
 *
 * \brief The component parameters, the binary interaction coefficients and
 *        the LBC viscosity coefficients of an equation-of-state region of a
 *        deck. GenericOilGasWaterFluidSystem::initFromState() takes every region.
 *
 * It does not depend on the number of components of the fluid system, so a
 * program can read a deck before it knows that number.
 *
 * \param config the compositional configuration of the deck
 * \param eos_region the zero-based region, below the number of
 *        equation-of-state regions of the deck (TABDIMS item 9)
 *
 * \throw std::runtime_error if the deck gives neither VCRIT nor ZCRIT
 */
template <class Scalar>
CompositionalRegionParams<Scalar>
compositionalRegionParams(const CompositionalConfig& config, const std::size_t eos_region)
{
    const auto& names = config.compName();
    const auto& eos_props = config.eosProps(eos_region);
    // Absent OMEGAA and OMEGAB entries hold the constants of the EOS type.
    const auto& omega_a = config.omegaA(eos_region);
    const auto& omega_b = config.omegaB(eos_region);

    // Critical volume [m^3/mol] of a component. ZCRIT, when given, takes
    // precedence over VCRIT: Vc = Zc R Tc / Pc.
    const auto critical_volume = [&eos_props](const std::size_t compIdx) {
        if (!eos_props.critical_z_factor.empty()) {
            return eos_props.critical_z_factor[compIdx] * Constants<double>::R
                * eos_props.critical_temperature[compIdx] / eos_props.critical_pressure[compIdx];
        }
        if (eos_props.critical_volume.empty()) {
            throw std::runtime_error("The equation of state needs the critical volumes "
                                     "from VCRIT or the critical Z-factors from ZCRIT.");
        }
        return eos_props.critical_volume[compIdx];
    };

    CompositionalRegionParams<Scalar> params;
    for (std::size_t c = 0; c < config.numComps(); ++c) {
        // we use m^3/kmol for the critic volume in the flash calculation, so we multiply 1.e3
        // for the critic volume
        params.components.emplace_back(names[c],
                                       static_cast<Scalar>(eos_props.molecular_weights[c]),
                                       static_cast<Scalar>(eos_props.critical_temperature[c]),
                                       static_cast<Scalar>(eos_props.critical_pressure[c]),
                                       static_cast<Scalar>(critical_volume(c) * 1.e3),
                                       static_cast<Scalar>(eos_props.acentric_factors[c]),
                                       c < eos_props.volume_shifts.size()
                                           ? static_cast<Scalar>(eos_props.volume_shifts[c])
                                           : Scalar {0},
                                       static_cast<Scalar>(omega_a[c]),
                                       static_cast<Scalar>(omega_b[c]));
    }

    const auto& bic = eos_props.binary_interaction_coefficient;
    params.interaction_coefficients.assign(bic.begin(), bic.end());

    const auto& lbc = config.lbcCoefficients();
    std::ranges::copy(lbc, params.lbc_coefficients.begin());

    return params;
}

/*!
 * \ingroup FluidSystem
 *
 * \brief A two phase system that can contain NumComp components
 *
 * \tparam Scalar  The floating-point type that specifies the precision of the numerical operations.
 * \tparam NumComp The number of the components in the fluid system.
 */
    template<class Scalar, int NumComp, bool enableWater>
    class GenericOilGasWaterFluidSystem
        : public BaseFluidSystem<Scalar, GenericOilGasWaterFluidSystem<Scalar, NumComp, enableWater> > {
    public:
        // TODO: I do not think these should be constant in fluidsystem, will try to make it non-constant later
        static constexpr bool waterEnabled = enableWater;
        static constexpr int numPhases = enableWater ? 3 : 2;
        static constexpr int numComponents = NumComp;
        static constexpr int numMisciblePhases = 2;
        // \Note: not totally sure when we should distinguish numMiscibleComponents and numComponents.
        // Possibly when with a dummy phase like water?
        static constexpr int numMiscibleComponents = NumComp;
        // TODO: phase location should be more general
        static constexpr int oilPhaseIdx = 0;
        static constexpr int gasPhaseIdx = 1;
        static constexpr int waterPhaseIdx = 2;

        static constexpr int waterCompIdx = -1;
        static constexpr int oilCompIdx = 0;
        static constexpr int gasCompIdx = 1;
        static constexpr int compositionSwitchIdx = -1; // equil initializer

        //! The parameter cache; PureType is that of the pure-component
        //! parameters of the equation of state, see PTFlashParameterCache.
        template <class ValueType, class PureType = ValueType>
        using ParameterCache = Opm::PTFlashParameterCache<ValueType, GenericOilGasWaterFluidSystem<Scalar, NumComp, enableWater>, PureType>;
        using ViscosityModel = Opm::ViscosityModels<Scalar, GenericOilGasWaterFluidSystem<Scalar, NumComp, enableWater>>;
        using CubicEOS = Opm::CubicEOS<Scalar, GenericOilGasWaterFluidSystem<Scalar, NumComp, enableWater>>;
        using WaterPvt = WaterPvtMultiplexer<Scalar>;
        using EOSType = CompositionalConfig::EOSType;

        using ComponentParam = CompositionalComponentParam<Scalar>;

        static bool phaseIsActive(unsigned phaseIdx)
        {
            if constexpr (enableWater) {
                assert(phaseIdx < numPhases);
                return true;
            }
            else {
                if (phaseIdx == waterPhaseIdx)
                    return false;
                assert(phaseIdx < numPhases);
                return true;
            }
        }

        template<typename Param>
        static void addComponent(const Param& param)
        {
            auto& components = eos_regions_.front().components;
            // Check if the current size is less than the maximum allowed components.
            if (components.size() < numComponents) {
                components.push_back(param);
            } else {
                // Adding another component would exceed the limit.
                throw std::runtime_error {
                    fmt::format("The fluid system has reached its maximum capacity of {} "
                                "components, the component '{}' cannot be added.",
                                NumComp, param.name)
                };
            }
        }

        /*!
         * \brief Set the binary interaction coefficients of the components,
         *        for a fluid system that is configured without a deck.
         *
         * \param bic the coefficients as a packed lower triangle in the order
         *        (1,0), (2,0), (2,1), (3,0), ..., the order in which
         *        interactionCoefficient() reads them. An empty vector sets all
         *        coefficients to zero.
         *
         * \throw std::invalid_argument if bic is neither empty nor of size
         *        numComponents * (numComponents - 1) / 2
         */
        static void setInteractionCoefficients(std::vector<Scalar> bic)
        {
            const auto expected = static_cast<std::size_t>(numComponents) * (numComponents - 1) / 2;
            if (!bic.empty() && bic.size() != expected) {
                throw std::invalid_argument {
                    fmt::format("Expected {} binary interaction coefficients for {} "
                                "components, or none, got {}.",
                                expected, NumComp, bic.size())
                };
            }
            eos_regions_.front().interaction_coefficients = std::move(bic);
        }

        /*!
         * \brief Set the coefficients of the Lorentz-Bray-Clark viscosity
         *        correlation, for a fluid system that is configured without
         *        a deck. From a deck, they come from the LBCCOEF keyword.
         *        init() restores the defaults.
         */
        static void setLbcCoefficients(const std::array<Scalar, 5>& lbc)
        {
            lbc_coefficients_ = lbc;
        }

        /*!
         * \brief Initialize the fluid system using an ECL deck object
         */
        static void initFromState(const EclipseState& eclState, const Schedule& schedule)
        {
            const auto& comp_config = eclState.compositionalConfig();
            // how should we utilize the numComps from the CompositionalConfig?
            using FluidSystem = GenericOilGasWaterFluidSystem<Scalar, NumComp, enableWater>;
            const std::size_t num_comps = comp_config.numComps();

            // CompositionalConfig is left empty for input the compositional path
            // cannot handle - CO2STORE and H2STORE runs return before any of it
            // is read - so reading the EOS properties below would index an empty
            // container.
            if (num_comps == 0) {
                throw std::runtime_error {
                    fmt::format("The deck has no equation-of-state description, but "
                                "this run needs a compositional fluid system with {} "
                                "components.  CO2STORE and H2STORE runs do not carry "
                                "one; use flow for those decks.", NumComp)
                };
            }

            if (num_comps != NumComp) {
                throw std::runtime_error {
                    fmt::format("The deck describes {} components, but this fluid "
                                "system was built for {}.", num_comps, NumComp)
                };
            }

            // With several reservoir EOS regions, each keeps its own properties
            // and equation of state. The molecular weights must agree: component
            // masses cross region boundaries unchanged, which would otherwise
            // change their amounts. Every region is read before the static data
            // changes, so a rejected deck leaves the fluid system as it was.
            const auto num_eos_regions = eclState.runspec().tabdims().getNumEosRes();
            const auto& molecular_weights = comp_config.eosProps(0).molecular_weights;
            std::vector<EosRegion> eos_regions;
            eos_regions.reserve(num_eos_regions);
            for (std::size_t region = 0; region < num_eos_regions; ++region) {
                if (comp_config.eosProps(region).molecular_weights != molecular_weights) {
                    throw std::runtime_error {
                        fmt::format("The molecular weights of EOS region {} differ from "
                                    "those of EOS region 1. All reservoir EOS regions "
                                    "must use the same molecular weights.", region + 1)
                    };
                }
                auto params = compositionalRegionParams<Scalar>(comp_config, region);
                eos_regions.push_back({
                    .components = std::move(params.components),
                    .interaction_coefficients = std::move(params.interaction_coefficients),
                    .eos_type = comp_config.eosType(region),
                });
            }

            FluidSystem::init();
            eos_regions_ = std::move(eos_regions);
            eos_type_from_deck_ = true;
            std::ranges::copy(comp_config.lbcCoefficients(), lbc_coefficients_.begin());

            // Init. water pvt from deck
            waterPvt_->initFromState(eclState, schedule);

        }

        static void init()
        {
            waterPvt_ = std::make_shared<WaterPvt>();
            // Discard the previous configuration so subsequent component
            // registrations replace it.
            eos_regions_.assign(1, EosRegion{});
            eos_regions_.front().components.reserve(numComponents);
            eos_type_from_deck_ = false;
            lbc_coefficients_ = ViscosityModel::defaultLBCCoefficients();
        }

        /*!
        * \brief Set the pressure-volume-saturation (PVT) relations for the water phase.
        */
        static void setWaterPvt(std::shared_ptr<WaterPvt> pvtObj)
        { waterPvt_ = std::move(pvtObj); }

        //! The number of reservoir EOS regions.
        static std::size_t numEosRegions()
        { return eos_regions_.size(); }

        /*!
         * \brief The equation of state of a reservoir EOS region.
         *
         * \param eosRegionIdx The reservoir EOS region.
         */
        static EOSType eosType(unsigned eosRegionIdx)
        {
            checkEosRegion_(eosRegionIdx);
            return eos_regions_[eosRegionIdx].eos_type;
        }

        /*!
         * \brief Set the equation of state of a fluid system set up without a
         *        deck. It is Peng-Robinson unless set here.
         *
         * A deck fills absent OMEGAA and OMEGAB entries with the constants of
         * its equation of state, so a fluid system initialised from a deck
         * keeps the deck's equation of state and rejects the call.
         */
        static void setEosType(const EOSType type)
        {
            if (eos_type_from_deck_) {
                throw std::logic_error("The equation of state of a fluid system "
                                       "initialised from a deck cannot be changed.");
            }
            eos_regions_.front().eos_type = type;
        }

        /*!
         * \brief The acentric factor of a component [].
         *
         * \copydetails Doxygen::compIdxParam
         * \param compIdx Component index
         * \param eosRegionIdx The reservoir EOS region.
         */
        static Scalar acentricFactor(unsigned compIdx, unsigned eosRegionIdx)
        {
            assert(isConsistent());
            assert(compIdx < numComponents);

            return regionComponents_(eosRegionIdx)[compIdx].acentric_factor;
        }

        /*!
         * \brief Dimensionless volume-translation coefficient (SSHIFT).
         *
         * The component volume correction is s_c b_c, where b_c is the
         * equation-of-state covolume.
         *
         * \copydetails Doxygen::compIdxParam
         * \param compIdx Component index
         * \param eosRegionIdx The reservoir EOS region.
         */
        static Scalar volumeShift(unsigned compIdx, unsigned eosRegionIdx)
        {
            assert(isConsistent());
            assert(compIdx < numComponents);

            return regionComponents_(eosRegionIdx)[compIdx].volume_shift;
        }

        /*!
         * \brief The \f$\Omega_a\f$ of a component from OMEGAA, or nothing
         *        when the constant of the equation of state applies.
         *
         * \copydetails Doxygen::compIdxParam
         * \param compIdx Component index
         * \param eosRegionIdx The reservoir EOS region.
         */
        static std::optional<Scalar> omegaA(unsigned compIdx, unsigned eosRegionIdx)
        {
            assert(isConsistent());
            assert(compIdx < numComponents);

            return regionComponents_(eosRegionIdx)[compIdx].omega_a;
        }

        /*!
         * \brief The \f$\Omega_b\f$ of a component from OMEGAB, or nothing
         *        when the constant of the equation of state applies.
         *
         * \copydetails Doxygen::compIdxParam
         * \param compIdx Component index
         * \param eosRegionIdx The reservoir EOS region.
         */
        static std::optional<Scalar> omegaB(unsigned compIdx, unsigned eosRegionIdx)
        {
            assert(isConsistent());
            assert(compIdx < numComponents);

            return regionComponents_(eosRegionIdx)[compIdx].omega_b;
        }

        /*!
         * \brief Critical temperature of a component [K].
         *
         * \copydetails Doxygen::compIdxParam
         * \param compIdx Component index
         * \param eosRegionIdx The reservoir EOS region.
         */
        static Scalar criticalTemperature(unsigned compIdx, unsigned eosRegionIdx)
        {
            assert(isConsistent());
            assert(compIdx < numComponents);

            return regionComponents_(eosRegionIdx)[compIdx].critic_temp;
        }
        /*!
         * \brief Critical pressure of a component [Pa].
         *
         * \copydetails Doxygen::compIdxParam
         * \param compIdx Component index
         * \param eosRegionIdx The reservoir EOS region.
         */
        static Scalar criticalPressure(unsigned compIdx, unsigned eosRegionIdx)
        {
            assert(isConsistent());
            assert(compIdx < numComponents);

            return regionComponents_(eosRegionIdx)[compIdx].critic_pres;
        }
        /*!
        * \brief Critical volume of a component [m3].
        *
        * \copydetails Doxygen::compIdxParam
        * \param compIdx Component index
        * \param eosRegionIdx The reservoir EOS region.
        */
        static Scalar criticalVolume(unsigned compIdx, unsigned eosRegionIdx)
        {
            assert(isConsistent());
            assert(compIdx < numComponents);

            return regionComponents_(eosRegionIdx)[compIdx].critic_vol;
        }

        //! \copydoc BaseFluidSystem::molarMass
        static Scalar molarMass(unsigned compIdx)
        {
            assert(isConsistent());
            assert(compIdx < numComponents);

            return eos_regions_.front().components[compIdx].molar_mass;
        }

        /*!
         * \brief Coefficients for the Lorentz-Bray-Clark viscosity correlation.
         *
         * Defaults to the standard LBC coefficients unless modified
         * with the LBCCOEF keyword.
         */
        static const std::array<Scalar, 5>& lbcCoefficients()
        { return lbc_coefficients_; }

        /*!
         * \brief Returns the interaction coefficient for two components.
         *
         * \param comp1Idx Component 1 index
         * \param comp2Idx Component 2 index
         * \param eosRegionIdx The reservoir EOS region.
         */
        static Scalar interactionCoefficient(unsigned comp1Idx, unsigned comp2Idx,
                                             unsigned eosRegionIdx)
        {
            assert(isConsistent());
            assert(comp1Idx < numComponents);
            assert(comp2Idx < numComponents);
            const auto& coefficients = regionInteractionCoefficients_(eosRegionIdx);
            if (coefficients.empty() || comp2Idx == comp1Idx) {
                return 0.0;
            }
            // make sure row is the bigger value compared to column number
            const auto [column, row] = std::minmax(comp1Idx, comp2Idx);
            const unsigned index = (row * (row - 1) / 2 + column); // it is the current understanding
            return coefficients[index];
        }

        //! \copydoc BaseFluidSystem::phaseName
        static std::string_view phaseName(unsigned phaseIdx)
        {
                static const std::string_view name[] = {"o",  // oleic phase
                                                        "g",  // gas phase
                                                        "w"};  // aqueous phase

                assert(phaseIdx < numPhases);
                return name[phaseIdx];
        }

        //! \copydoc BaseFluidSystem::componentName
        static std::string_view componentName(unsigned compIdx)
        {
            assert(isConsistent());
            assert(compIdx < numComponents);

            return eos_regions_.front().components[compIdx].name;
        }

        /*!
         * \copydoc BaseFluidSystem::density
         */
        template <class FluidState, class LhsEval = typename FluidState::ValueType, class ParamCacheEval = LhsEval>
        static LhsEval density(const FluidState& fluidState,
                               const ParameterCache<ParamCacheEval>& paramCache,
                               unsigned phaseIdx)
        {
            assert(isConsistent());
            assert(phaseIdx < numPhases);

            if (phaseIdx == oilPhaseIdx || phaseIdx == gasPhaseIdx) {
                // Density uses the translated volume; fugacity coefficients
                // use the unshifted equation-of-state root.
                const auto Vm = paramCache.correctedMolarVolume(phaseIdx);
                return decay<LhsEval>(fluidState.averageMolarMass(phaseIdx) / Vm);
            }
            else {
                const LhsEval& p = decay<LhsEval>(fluidState.pressure(phaseIdx));
                const LhsEval& T = decay<LhsEval>(fluidState.temperature(phaseIdx));
                const unsigned pvtRegionIdx = paramCache.pvtRegionIndex();
                const Scalar& rho_w_ref = waterPvt_->waterReferenceDensity(pvtRegionIdx);
                const LhsEval& bw = waterPvt_->inverseFormationVolumeFactor(pvtRegionIdx, T, p, LhsEval(0.0), LhsEval(0.0));
                return rho_w_ref * bw;
            }

            return {};
        }

        //! \copydoc BaseFluidSystem::viscosity
        template <class FluidState, class LhsEval = typename FluidState::ValueType, class ParamCacheEval = LhsEval>
        static LhsEval viscosity(const FluidState& fluidState,
                                 const ParameterCache<ParamCacheEval>& paramCache,
                                 unsigned phaseIdx)
        {
            assert(isConsistent());
            assert(phaseIdx < numPhases);

            if (phaseIdx == oilPhaseIdx || phaseIdx == gasPhaseIdx) {
                // LBC is a reduced-density correlation, so use the physical
                // molar density after applying SSHIFT.
                const auto rho = density(fluidState, paramCache, phaseIdx);
                const auto molarDensity = rho / fluidState.averageMolarMass(phaseIdx);
                return decay<LhsEval>(
                    ViscosityModel::LBCWithMolarDensity(fluidState, molarDensity, phaseIdx,
                                                        paramCache.eosRegionIndex()));
            }
            else {
                const LhsEval& p = decay<LhsEval>(fluidState.pressure(phaseIdx));
                const LhsEval& T = decay<LhsEval>(fluidState.temperature(phaseIdx));
                return waterPvt_->viscosity(paramCache.pvtRegionIndex(), T, p, LhsEval(0.0), LhsEval(0.0));
            }
        }

        //! The properties phasePropertyDerivatives() gives, at these indices.
        enum PhaseProperty {
            correctedMolarVolumeIdx = 0, //!< the parameter cache's correctedMolarVolume()
            compressFactorIdx = 1, //!< p V / (R T) of the cache's molarVolume()
            densityIdx = 2, //!< density()
            viscosityIdx = 3, //!< viscosity()
            numPhaseProperties = 4
        };

        //! The values of the properties of phasePropertyDerivatives().
        using PhasePropertyValues = std::array<Scalar, numPhaseProperties>;
        //! Their derivatives: [property][j] in the mole fraction x_j of the
        //! phase, [property][numComponents] in its pressure.
        using PhasePropertySlopes
            = std::array<std::array<Scalar, numComponents + 1>, numPhaseProperties>;

        /*!
         * \brief The properties of an oil or gas phase that a flash model takes
         *        after the flash, on values, with their derivatives in the mole
         *        fractions of the phase and in its pressure at a constant
         *        temperature: see PhaseProperty.
         *
         * They are computed by the code generated from the equations of the
         * cubic equation of state, the volume translation, density() and the
         * LBC viscosity of viscosity() by bin/genCubicEOSDerivatives.py
         * (PhasePropertyDerivatives.hpp), from the phase as \p paramCache
         * holds it after updatePhase() on values. A caller with automatic
         * derivatives assembles its own from these and the derivatives of the
         * phase's mole fractions and pressure, instead of evaluating the
         * equation of state and the viscosity with them.
         *
         * \return false where the generated code does not apply: no code for
         *         this number of components, a mole fraction outside [0, 1],
         *         the molar volume at its floor or the root not above the
         *         covolume, a viscosity that is not positive. The caller then
         *         evaluates the properties as before.
         */
        template <class FluidState>
        static bool phasePropertyDerivatives(const FluidState& fluidState,
                                             const ParameterCache<Scalar>& paramCache,
                                             unsigned phaseIdx,
                                             PhasePropertyValues& values,
                                             PhasePropertySlopes& slopes)
        {
#if OPM_EOS_DERIVATIVES == 1
            return tracedPhaseProperties_(fluidState, paramCache, phaseIdx, values, slopes);
#elif OPM_EOS_DERIVATIVES == 2
            return automaticPhaseProperties_(fluidState, paramCache, phaseIdx, values, slopes);
#elif OPM_EOS_DERIVATIVES == 3
            return false;
#endif
            if constexpr (!PhasePropertyDerivatives::available<numComponents>
                          || !std::is_same_v<Scalar, double>) {
                return false;
            }
            else {
                assert(phaseIdx == static_cast<unsigned>(oilPhaseIdx)
                       || phaseIdx == static_cast<unsigned>(gasPhaseIdx));
                constexpr int n = numComponents;
                const unsigned eosRegionIdx = paramCache.eosRegionIndex();
                const Scalar T = scalarValue(fluidState.temperature(phaseIdx));
                std::array<Scalar, n> x, b, s, M, vc, Tc, Mm, sqrtMm, pca, mys;
                std::array<Scalar, n * n> a;
                for (unsigned i = 0; i < n; ++i) {
                    x[i] = scalarValue(fluidState.moleFraction(phaseIdx, i));
                    // the mixing rule clamps a mole fraction to [0, 1]
                    if (!(x[i] >= 0.0 && x[i] <= 1.0)) {
                        return false;
                    }
                    b[i] = paramCache.Bi(phaseIdx, i);
                    s[i] = volumeShift(i, eosRegionIdx);
                    for (unsigned j = 0; j < n; ++j) {
                        a[i * n + j] = paramCache.aCache(phaseIdx, i, j);
                    }
                    // the component constants as ViscosityModels::LBCWithMolarDensity() takes them
                    M[i] = molarMass(i);
                    vc[i] = criticalVolume(i, eosRegionIdx) / prefix::kilo;
                    Tc[i] = criticalTemperature(i, eosRegionIdx);
                    Mm[i] = molarMass(i) * prefix::kilo;
                    sqrtMm[i] = std::sqrt(Mm[i]);
                    pca[i] = criticalPressure(i, eosRegionIdx) / unit::atm;
                    mys[i] = ViscosityModel::lowPressureViscosity(T, i, eosRegionIdx);
                }
                const Scalar p = scalarValue(fluidState.pressure(phaseIdx));
                const Scalar Vm = paramCache.molarVolume(phaseIdx);
                const Scalar B = paramCache.B(phaseIdx);
                const Scalar R = Constants<Scalar>::R;
                // the compressibility factor as CubicEOS computes it
                const Scalar Z = p * Vm / (R * T);
                if (!(Vm > CubicEOS::minMolarVolume) || !(Z > B)) {
                    return false;
                }
                std::array<Scalar, numPhaseProperties * (n + 1)> slope;
                PhasePropertyDerivatives::phaseProperties<n>(
                    x.data(), a.data(), b.data(), s.data(), M.data(), vc.data(), Tc.data(),
                    Mm.data(), sqrtMm.data(), pca.data(), mys.data(), lbcCoefficients().data(),
                    paramCache.A(phaseIdx), B, Z, paramCache.m1(phaseIdx), paramCache.m2(phaseIdx),
                    p, T, R, values.data(), slope.data());
                // LBCWithMolarDensity() throws for a viscosity that is not positive
                if (!(values[viscosityIdx] > 0.0)) {
                    return false;
                }
                for (unsigned q = 0; q < numPhaseProperties; ++q) {
                    for (unsigned j = 0; j <= n; ++j) {
                        slopes[q][j] = slope[q * (n + 1) + j];
                    }
                }
                return true;
            }
        }

        /*!
         * \copydoc BaseFluidSystem::fugacityCoefficient
         *
         * The cubic EOS is evaluated on the unshifted root, and the SSHIFT
         * translation enters as the per-component factor exp(-p s_c b_c /
         * (R T)), written here as exp(-s_c B_c) since B_c = b_c p / (R T).
         * The factor is the same in both phases at equal phase pressure and
         * temperature, so it cancels from the equilibrium ratios and leaves
         * the phase split untouched.
         */
        template <class FluidState, class LhsEval = typename FluidState::ValueType,
                  class ParamCacheEval = LhsEval, class PureEval = ParamCacheEval>
        static LhsEval fugacityCoefficient(const FluidState& fluidState,
                                           const ParameterCache<ParamCacheEval, PureEval>& paramCache,
                                           unsigned phaseIdx,
                                           unsigned compIdx)
        {
            if (waterEnabled && phaseIdx == static_cast<unsigned int>(waterPhaseIdx))
                return LhsEval(0.0);

            assert(isConsistent());
            assert(phaseIdx < numPhases);
            assert(compIdx < numComponents);

            const auto fugCoeff =
                CubicEOS::computeFugacityCoefficient(fluidState, paramCache, phaseIdx, compIdx);
            // exp(-s_c B_c), computed with B_c by the parameter cache.
            const auto translation = paramCache.volumeTranslationFactor(phaseIdx, compIdx);

            return decay<LhsEval>(fugCoeff * translation);
        }

        /*!
         * \brief The fugacity coefficients of all components in a phase,
         *        fugacityCoefficient() of each component with the terms the
         *        components share evaluated once.
         *
         * \param fugCoeffs Receives the coefficient of component i at index i.
         */
        template <class FluidState, class Coefficients, class ParamCacheEval,
                  class PureEval = ParamCacheEval>
        static void fugacityCoefficients(const FluidState& fluidState,
                                         const ParameterCache<ParamCacheEval, PureEval>& paramCache,
                                         unsigned phaseIdx,
                                         Coefficients& fugCoeffs)
        {
            using LhsEval = typename FluidState::ValueType;
            if (waterEnabled && phaseIdx == static_cast<unsigned int>(waterPhaseIdx)) {
                for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
                    fugCoeffs[compIdx] = LhsEval(0.0);
                }
                return;
            }

            assert(isConsistent());
            assert(phaseIdx < numPhases);

            CubicEOS::computeFugacityCoefficients(fluidState, paramCache, phaseIdx, fugCoeffs);
            for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
                const auto translation = paramCache.volumeTranslationFactor(phaseIdx, compIdx);
                fugCoeffs[compIdx] = decay<LhsEval>(fugCoeffs[compIdx] * translation);
            }
        }

        /*!
         * \brief The fugacity coefficients of all components of an oil or gas
         *        phase on values, as fugacityCoefficients() gives them, and the
         *        derivatives of their logarithms in the mole fractions of the
         *        phase [and in its pressure].
         *
         * Where the phase is regular, mole fractions in [0, 1], the root of
         * its cubic above the covolume and the volume floor and every
         * coefficient inside its limits, the coefficients and derivatives are
         * those of the code generated from the equation of state by
         * bin/genCubicEOSDerivatives.py (CubicEOSDerivatives.hpp), from the
         * phase as \p paramCache holds it after updatePhase(). Elsewhere, and
         * for a number of components not generated, they are those of
         * automatic differentiation of fugacityCoefficients(), the equation of
         * state as it is written, in one evaluation of the phase whose
         * variables are its own mole fractions [and its pressure]: a phase
         * depends on nothing else. The pure-component parameters depend on
         * temperature and pressure only; without the pressure derivative they
         * are plain numbers there, taken from \p paramCache where it holds
         * them for the phase's temperature and pressure.
         *
         * \param lnPhiDerivatives Receives \f$\partial \ln\phi_i / \partial x_j\f$
         *                         at [i][j], unless it is null.
         * \param lnPhiPressureDerivatives Receives \f$\partial \ln\phi_i / \partial p\f$
         *                                 at i, unless it is null.
         *
         * \throws NumericalProblem where fugacityCoefficients() does.
         */
        template <class FluidState, class Coefficients, class Derivatives, class ParamCacheEval>
        static void fugacityCoefficientsAndDerivatives(const FluidState& fluidState,
                                                       const ParameterCache<ParamCacheEval>& paramCache,
                                                       unsigned phaseIdx,
                                                       Coefficients& fugCoeffs,
                                                       Derivatives* lnPhiDerivatives,
                                                       Coefficients* lnPhiPressureDerivatives = nullptr)
        {
            assert(isConsistent());
            assert(phaseIdx == static_cast<unsigned>(oilPhaseIdx)
                   || phaseIdx == static_cast<unsigned>(gasPhaseIdx));

#if OPM_EOS_DERIVATIVES == 0
            if constexpr (CubicEOSDerivatives::available<numComponents>
                          && std::is_same_v<ParamCacheEval, double> && std::is_same_v<Scalar, double>) {
                if (generatedDerivatives_(fluidState, paramCache, phaseIdx, fugCoeffs,
                                          lnPhiDerivatives, lnPhiPressureDerivatives)) {
                    return;
                }
            }
#elif OPM_EOS_DERIVATIVES == 1
            if constexpr (EosKernels::available<numComponents>
                          && std::is_same_v<ParamCacheEval, double> && std::is_same_v<Scalar, double>) {
                if (tracedDerivatives_(fluidState, paramCache, phaseIdx, fugCoeffs,
                                       lnPhiDerivatives, lnPhiPressureDerivatives)) {
                    return;
                }
            }
#endif
            if (lnPhiDerivatives != nullptr && lnPhiPressureDerivatives != nullptr) {
                lnPhiDerivatives_<true, true>(fluidState, paramCache, phaseIdx, fugCoeffs,
                                              lnPhiDerivatives, lnPhiPressureDerivatives);
            }
            else if (lnPhiDerivatives != nullptr) {
                lnPhiDerivatives_<true, false>(fluidState, paramCache, phaseIdx, fugCoeffs,
                                               lnPhiDerivatives, lnPhiPressureDerivatives);
            }
            else if (lnPhiPressureDerivatives != nullptr) {
                lnPhiDerivatives_<false, true>(fluidState, paramCache, phaseIdx, fugCoeffs,
                                               lnPhiDerivatives, lnPhiPressureDerivatives);
            }
            else {
                lnPhiDerivatives_<false, false>(fluidState, paramCache, phaseIdx, fugCoeffs,
                                                lnPhiDerivatives, lnPhiPressureDerivatives);
            }
        }

        // TODO: the following interfaces are needed by function checkFluidSystem()
        //! \copydoc BaseFluidSystem::isCompressible
        static bool isCompressible([[maybe_unused]] unsigned phaseIdx)
        {
            assert(phaseIdx < numPhases);

            return true;
        }

        //! \copydoc BaseFluidSystem::isIdealMixture
        static bool isIdealMixture([[maybe_unused]] unsigned phaseIdx)
        {
            assert(phaseIdx < numPhases);

            return false;
        }

        //! \copydoc BaseFluidSystem::isLiquid
        static bool isLiquid(unsigned phaseIdx)
        {
            assert(phaseIdx < numPhases);

            return (phaseIdx == oilPhaseIdx);
        }

        //! \copydoc BaseFluidSystem::isIdealGas
        static bool isIdealGas(unsigned phaseIdx)
        {
            assert(phaseIdx < numPhases);

            return (phaseIdx == gasPhaseIdx);
        }
        // the following funcitons are needed to compile the GenericOutputBlackoilModule
        // not implemented for this FluidSystem yet
        template <class LhsEval>
        static LhsEval convertXwGToxwG(const LhsEval&, unsigned)
        {
            assert(false && "convertXwGToxwG not implemented for GenericOilGasWaterFluidSystem!");
            return 0.;
        }
        template <class LhsEval>
        static LhsEval convertXoGToxoG(const LhsEval&, unsigned)
        {
            assert(false && "convertXoGToxoG not implemented for GenericOilGasWaterFluidSystem!");
            return 0.;
        }

        template <class LhsEval>
        static LhsEval convertxoGToXoG(const LhsEval&, unsigned)
        {
            assert(false && "convertxoGToXoG not implemented for GenericOilGasWaterFluidSystem!");
            return 0.;
        }

        template <class LhsEval>
        static LhsEval convertXgOToxgO(const LhsEval&, unsigned)
        {
            assert(false && "convertXgOToxgO not implemented for GenericOilGasWaterFluidSystem!");
            return 0.;
        }

        template <class LhsEval>
        static LhsEval convertRswToXwG(const LhsEval&, unsigned)
        {
            assert(false && "convertRswToXwG not implemented for GenericOilGasWaterFluidSystem!");
            return 0.;
        }

        template <class LhsEval>
        static LhsEval convertRvwToXgW(const LhsEval&, unsigned)
        {
            assert(false && "convertRvwToXgW not implemented for GenericOilGasWaterFluidSystem!");
            return 0.;
        }

        template <class LhsEval>
        static LhsEval convertXgWToxgW(const LhsEval&, unsigned)
        {
            assert(false && "convertXgWToxgW not implemented for GenericOilGasWaterFluidSystem!");
            return 0.;
        }

        static bool enableDissolvedGas()
        {
            return false;
        }

        static bool enableDissolvedGasInWater()
        {
            return false;
        }

        static bool enableVaporizedWater()
        {
            return false;
        }

        static bool enableVaporizedOil()
        {
            return false;
        }

    private:
        static bool isConsistent() {
            return eos_regions_.front().components.size() == NumComp;
        }

        // Rejects a region the fluid system does not hold.
        // Every component property passes through this check, so the throw
        // is kept out of line and the check itself inlines into the caller.
        static void checkEosRegion_(const unsigned eosRegionIdx)
        {
            if (eosRegionIdx >= numEosRegions()) [[unlikely]] {
                throwEosRegion_(eosRegionIdx);
            }
        }

        [[noreturn, gnu::noinline, gnu::cold]]
        static void throwEosRegion_(const unsigned eosRegionIdx)
        {
            throw std::out_of_range {
                fmt::format("EOS region {} is selected, but the fluid system has {}.",
                            eosRegionIdx + 1, numEosRegions())
            };
        }

        static const std::vector<ComponentParam>&
        regionComponents_(const unsigned eosRegionIdx)
        {
            checkEosRegion_(eosRegionIdx);
            return eos_regions_[eosRegionIdx].components;
        }

        static const std::vector<Scalar>&
        regionInteractionCoefficients_(const unsigned eosRegionIdx)
        {
            checkEosRegion_(eosRegionIdx);
            return eos_regions_[eosRegionIdx].interaction_coefficients;
        }

        //! One phase at its temperature, pressure and composition, as the
        //! parameter cache and the equation of state read it.
        template <class Value>
        struct PhaseState_
        {
            using ValueType = Value;

            Value temperature_;
            Value pressure_;
            std::array<Value, numComponents> moleFractions_;

            const Value& temperature(unsigned) const
            { return temperature_; }

            const Value& pressure(unsigned) const
            { return pressure_; }

            const Value& moleFraction(unsigned, unsigned compIdx) const
            { return moleFractions_[compIdx]; }

            Value averageMolarMass(unsigned) const
            {
                Value mass = 0.0;
                for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
                    mass += moleFractions_[compIdx] * molarMass(compIdx);
                }
                return mass;
            }
        };

        //! The index of an equation of state in EosKernels: m1 and m2 are constants there.
        static int eosKernelIndex_(const EOSType type)
        {
            switch (type) {
            case EOSType::PR:
            case EOSType::PRCORR: return 0;
            case EOSType::RK: return 1;
            case EOSType::SRK: return 2;
            default: return -1;
            }
        }

#if OPM_EOS_DERIVATIVES == 1
        //! fugacityCoefficientsAndDerivatives() from the code generated from the
        //! C++ (EosKernels.hpp) where the phase takes the traced path; false
        //! elsewhere.
        template <class FluidState, class ParamCache, class Coefficients, class Derivatives>
        static bool tracedDerivatives_(const FluidState& fluidState,
                                       const ParamCache& paramCache,
                                       const unsigned phaseIdx,
                                       Coefficients& fugCoeffs,
                                       Derivatives* lnPhiDerivatives,
                                       Coefficients* lnPhiPressureDerivatives)
        {
            constexpr int n = numComponents;
            const unsigned eosRegionIdx = paramCache.eosRegionIndex();
            const int eos = eosKernelIndex_(eosType(eosRegionIdx));
            std::array<Scalar, n> x, b, s, lnPhi, dp;
            std::array<Scalar, n * n> a, dx;
            for (unsigned i = 0; i < n; ++i) {
                x[i] = scalarValue(fluidState.moleFraction(phaseIdx, i));
                b[i] = paramCache.Bi(phaseIdx, i);
                s[i] = volumeShift(i, eosRegionIdx);
                for (unsigned j = 0; j < n; ++j) {
                    a[i * n + j] = paramCache.aCache(phaseIdx, i, j);
                }
            }
            const Scalar T = scalarValue(fluidState.temperature(phaseIdx));
            const Scalar p = scalarValue(fluidState.pressure(phaseIdx));
            const Scalar Vm = paramCache.molarVolume(phaseIdx);
            const Scalar A = paramCache.A(phaseIdx);
            const Scalar B = paramCache.B(phaseIdx);
            // the root above the covolume and the volume floor (CubicEOS throws or floors there)
            if (eos < 0 || !(Vm > CubicEOS::minMolarVolume)
                || !(p * Vm / (Constants<Scalar>::R * T) > paramCache.B(phaseIdx))) {
                return false;
            }
            const bool withComposition = lnPhiDerivatives != nullptr;
            const bool withPressure = lnPhiPressureDerivatives != nullptr;
            const auto kernel = [&](auto eosTag) {
                constexpr int e = decltype(eosTag)::value;
                if (withComposition && withPressure) {
                    return EosKernels::lnPhi<n, e, true, true>(x.data(), a.data(), b.data(), s.data(), A, B, Vm, p, T,
                                                               lnPhi.data(), dx.data(), dp.data());
                }
                if (withComposition) {
                    return EosKernels::lnPhi<n, e, true, false>(x.data(), a.data(), b.data(), s.data(), A, B, Vm, p, T,
                                                                lnPhi.data(), dx.data(), dp.data());
                }
                if (withPressure) {
                    return EosKernels::lnPhi<n, e, false, true>(x.data(), a.data(), b.data(), s.data(), A, B, Vm, p, T,
                                                                lnPhi.data(), dx.data(), dp.data());
                }
                return EosKernels::lnPhi<n, e, false, false>(x.data(), a.data(), b.data(), s.data(), A, B, Vm, p, T,
                                                             lnPhi.data(), dx.data(), dp.data());
            };
            const bool traced = eos == 0 ? kernel(std::integral_constant<int, 0>{})
                              : eos == 1 ? kernel(std::integral_constant<int, 1>{})
                                         : kernel(std::integral_constant<int, 2>{});
            if (!traced) {
                return false;
            }
            for (unsigned i = 0; i < n; ++i) {
                const Scalar coefficient = std::exp(lnPhi[i]);
                // a coefficient at its limits is clamped by CubicEOS
                if (!(coefficient >= CubicEOS::minFugacityCoefficient
                      && coefficient <= CubicEOS::maxFugacityCoefficient)) {
                    return false;
                }
                fugCoeffs[i] = coefficient * paramCache.volumeTranslationFactor(phaseIdx, i);
            }
            if (withComposition) {
                for (unsigned i = 0; i < n; ++i) {
                    for (unsigned j = 0; j < n; ++j) {
                        (*lnPhiDerivatives)[i][j] = dx[i * n + j];
                    }
                }
            }
            if (withPressure) {
                for (unsigned i = 0; i < n; ++i) {
                    (*lnPhiPressureDerivatives)[i] = dp[i];
                }
            }
            return true;
        }

        //! phasePropertyDerivatives() from the code generated from the C++.
        template <class FluidState>
        static bool tracedPhaseProperties_(const FluidState& fluidState,
                                           const ParameterCache<Scalar>& paramCache,
                                           const unsigned phaseIdx,
                                           PhasePropertyValues& values,
                                           PhasePropertySlopes& slopes)
        {
            if constexpr (!EosKernels::available<numComponents> || !std::is_same_v<Scalar, double>) {
                return false;
            }
            else {
                constexpr int n = numComponents;
                const unsigned eosRegionIdx = paramCache.eosRegionIndex();
                const int eos = eosKernelIndex_(eosType(eosRegionIdx));
                const Scalar T = scalarValue(fluidState.temperature(phaseIdx));
                const Scalar p = scalarValue(fluidState.pressure(phaseIdx));
                const Scalar Vm = paramCache.molarVolume(phaseIdx);
                if (eos < 0 || !(Vm > CubicEOS::minMolarVolume)
                    || !(p * Vm / (Constants<Scalar>::R * T) > paramCache.B(phaseIdx))) {
                    return false;
                }
                std::array<Scalar, n> x, b, s, M, Tc, pc, vc, mys;
                std::array<Scalar, n * n> a;
                for (unsigned i = 0; i < n; ++i) {
                    x[i] = scalarValue(fluidState.moleFraction(phaseIdx, i));
                    b[i] = paramCache.Bi(phaseIdx, i);
                    s[i] = volumeShift(i, eosRegionIdx);
                    M[i] = molarMass(i);
                    Tc[i] = criticalTemperature(i, eosRegionIdx);
                    pc[i] = criticalPressure(i, eosRegionIdx);
                    vc[i] = criticalVolume(i, eosRegionIdx);
                    mys[i] = ViscosityModel::lowPressureViscosity(T, i, eosRegionIdx);
                    for (unsigned j = 0; j < n; ++j) {
                        a[i * n + j] = paramCache.aCache(phaseIdx, i, j);
                    }
                }
                std::array<Scalar, numPhaseProperties * (n + 1)> slope;
                const auto kernel = [&](auto eosTag) {
                    constexpr int e = decltype(eosTag)::value;
                    return EosKernels::phaseProperties<n, e>(
                        x.data(), a.data(), b.data(), s.data(), M.data(),
                        Tc.data(), pc.data(), vc.data(), mys.data(), lbcCoefficients().data(),
                        paramCache.A(phaseIdx), paramCache.B(phaseIdx), Vm, p, T,
                        values.data(), slope.data());
                };
                const bool traced = eos == 0 ? kernel(std::integral_constant<int, 0>{})
                                  : eos == 1 ? kernel(std::integral_constant<int, 1>{})
                                             : kernel(std::integral_constant<int, 2>{});
                // the translated volume is positive where correctedMolarVolume() does not throw
                if (!traced || !(values[correctedMolarVolumeIdx] > 0.0)) {
                    return false;
                }
                for (unsigned q = 0; q < numPhaseProperties; ++q) {
                    for (unsigned j = 0; j <= n; ++j) {
                        slopes[q][j] = slope[q * (n + 1) + j];
                    }
                }
                return true;
            }
        }
#endif

        //! phasePropertyDerivatives() by automatic differentiation of the C++
        //! in the phase's own mole fractions and pressure: the fluid system's
        //! density() and viscosity() and the parameter cache on an evaluation
        //! with N + 1 derivatives.
        template <class FluidState>
        static bool automaticPhaseProperties_(const FluidState& fluidState,
                                              const ParameterCache<Scalar>& paramCache,
                                              const unsigned phaseIdx,
                                              PhasePropertyValues& values,
                                              PhasePropertySlopes& slopes)
        {
            constexpr int n = numComponents;
            using Eval = DenseAd::Evaluation<Scalar, n + 1>;
            PhaseState_<Eval> state;
            state.temperature_ = Eval(scalarValue(fluidState.temperature(phaseIdx)));
            state.pressure_ = Eval(scalarValue(fluidState.pressure(phaseIdx)));
            state.pressure_.setDerivative(n, 1.0);
            for (unsigned i = 0; i < n; ++i) {
                const Scalar x = scalarValue(fluidState.moleFraction(phaseIdx, i));
                if (!(x >= 0.0 && x <= 1.0)) {
                    return false;
                }
                state.moleFractions_[i] = Eval(x);
                state.moleFractions_[i].setDerivative(i, 1.0);
            }
            ParameterCache<Eval> cache(paramCache.eosRegionIndex());
            cache.setPvtRegionIndex(paramCache.pvtRegionIndex());
            cache.updatePhase(state, phaseIdx);
            const Scalar R = Constants<Scalar>::R;
            const std::array<Eval, numPhaseProperties> property = {
                cache.correctedMolarVolume(phaseIdx),
                (cache.molarVolume(phaseIdx) * state.pressure_) / (R * state.temperature_),
                density(state, cache, phaseIdx),
                viscosity(state, cache, phaseIdx)};
            for (unsigned q = 0; q < numPhaseProperties; ++q) {
                values[q] = property[q].value();
                for (unsigned j = 0; j <= n; ++j) {
                    slopes[q][j] = property[q].derivative(j);
                }
            }
            return true;
        }

        //! fugacityCoefficientsAndDerivatives() from the generated code, where the
        //! phase is regular; false where it is not.
        template <class FluidState, class ParamCache, class Coefficients, class Derivatives>
        static bool generatedDerivatives_(const FluidState& fluidState,
                                          const ParamCache& paramCache,
                                          const unsigned phaseIdx,
                                          Coefficients& fugCoeffs,
                                          Derivatives* lnPhiDerivatives,
                                          Coefficients* lnPhiPressureDerivatives)
        {
            constexpr int n = numComponents;
            std::array<Scalar, n> x, b, s, lnPhi, dp;
            std::array<Scalar, n * n> a, dx;
            for (unsigned i = 0; i < n; ++i) {
                x[i] = scalarValue(fluidState.moleFraction(phaseIdx, i));
                // the mixing rule clamps a mole fraction to [0, 1]
                if (!(x[i] >= 0.0 && x[i] <= 1.0)) {
                    return false;
                }
                b[i] = paramCache.Bi(phaseIdx, i);
                s[i] = volumeShift(i, paramCache.eosRegionIndex());
                for (unsigned j = 0; j < n; ++j) {
                    a[i * n + j] = paramCache.aCache(phaseIdx, i, j);
                }
            }
            const Scalar T = scalarValue(fluidState.temperature(phaseIdx));
            const Scalar p = scalarValue(fluidState.pressure(phaseIdx));
            const Scalar Vm = paramCache.molarVolume(phaseIdx);
            const Scalar A = paramCache.A(phaseIdx);
            const Scalar B = paramCache.B(phaseIdx);
            // the compressibility factor as CubicEOS computes it
            const Scalar Z = p * Vm / (Constants<Scalar>::R * T);
            if (!(Vm > CubicEOS::minMolarVolume) || !(Z > B)) {
                return false;
            }
            const Scalar m1 = paramCache.m1(phaseIdx);
            const Scalar m2 = paramCache.m2(phaseIdx);
            if (lnPhiDerivatives != nullptr && lnPhiPressureDerivatives != nullptr) {
                CubicEOSDerivatives::lnPhiDerivatives<n, true, true>(
                    x.data(), a.data(), b.data(), s.data(), A, B, Z, m1, m2, p,
                    lnPhi.data(), dx.data(), dp.data());
            }
            else if (lnPhiDerivatives != nullptr) {
                CubicEOSDerivatives::lnPhiDerivatives<n, true, false>(
                    x.data(), a.data(), b.data(), s.data(), A, B, Z, m1, m2, p,
                    lnPhi.data(), dx.data(), dp.data());
            }
            else if (lnPhiPressureDerivatives != nullptr) {
                CubicEOSDerivatives::lnPhiDerivatives<n, false, true>(
                    x.data(), a.data(), b.data(), s.data(), A, B, Z, m1, m2, p,
                    lnPhi.data(), dx.data(), dp.data());
            }
            else {
                CubicEOSDerivatives::lnPhiDerivatives<n, false, false>(
                    x.data(), a.data(), b.data(), s.data(), A, B, Z, m1, m2, p,
                    lnPhi.data(), dx.data(), dp.data());
            }
            for (unsigned i = 0; i < n; ++i) {
                const Scalar coefficient = std::exp(lnPhi[i]);
                // a coefficient at its limits is clamped by CubicEOS
                if (!(coefficient >= CubicEOS::minFugacityCoefficient
                      && coefficient <= CubicEOS::maxFugacityCoefficient)) {
                    return false;
                }
                fugCoeffs[i] = coefficient * paramCache.volumeTranslationFactor(phaseIdx, i);
            }
            if (lnPhiDerivatives != nullptr) {
                for (unsigned i = 0; i < n; ++i) {
                    for (unsigned j = 0; j < n; ++j) {
                        (*lnPhiDerivatives)[i][j] = dx[i * n + j];
                    }
                }
            }
            if (lnPhiPressureDerivatives != nullptr) {
                for (unsigned i = 0; i < n; ++i) {
                    (*lnPhiPressureDerivatives)[i] = dp[i];
                }
            }
            return true;
        }

        //! fugacityCoefficientsAndDerivatives() with the derivatives asked for.
        template <bool withComposition, bool withPressure, class FluidState, class ParamCache,
                  class Coefficients, class Derivatives>
        static void lnPhiDerivatives_(const FluidState& fluidState,
                                      const ParamCache& paramCache,
                                      const unsigned phaseIdx,
                                      Coefficients& fugCoeffs,
                                      Derivatives* lnPhiDerivatives,
                                      Coefficients* lnPhiPressureDerivatives)
        {
            constexpr int pressureVar = withComposition ? numComponents : 0;
            constexpr int numVars = pressureVar + (withPressure ? 1 : 0);
            using Eval = std::conditional_t<numVars == 0, Scalar, DenseAd::Evaluation<Scalar, numVars>>;
            using PureEval = std::conditional_t<withPressure, Eval, Scalar>;

            PhaseState_<Eval> state;
            state.temperature_ = Eval(scalarValue(fluidState.temperature(phaseIdx)));
            state.pressure_ = Eval(scalarValue(fluidState.pressure(phaseIdx)));
            if constexpr (withPressure) {
                state.pressure_.setDerivative(pressureVar, 1.0);
            }
            for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
                state.moleFractions_[compIdx]
                    = Eval(scalarValue(fluidState.moleFraction(phaseIdx, compIdx)));
                if constexpr (withComposition) {
                    state.moleFractions_[compIdx].setDerivative(compIdx, 1.0);
                }
            }

            ParameterCache<Eval, PureEval> cache(paramCache.eosRegionIndex());
            if constexpr (requires { cache.takePure(paramCache, state, phaseIdx); }) {
                cache.takePure(paramCache, state, phaseIdx);
            }
            cache.updatePhase(state, phaseIdx);
            std::array<Eval, numComponents> coefficients;
            fugacityCoefficients(state, cache, phaseIdx, coefficients);

            for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
                fugCoeffs[compIdx] = scalarValue(coefficients[compIdx]);
                if constexpr (numVars > 0) {
                    // d ln(phi) = d phi / phi, as automatic differentiation of log() has it
                    const Scalar inverse = 1.0 / coefficients[compIdx].value();
                    if constexpr (withComposition) {
                        for (unsigned compJIdx = 0; compJIdx < numComponents; ++compJIdx) {
                            (*lnPhiDerivatives)[compIdx][compJIdx]
                                = inverse * coefficients[compIdx].derivative(compJIdx);
                        }
                    }
                    if constexpr (withPressure) {
                        (*lnPhiPressureDerivatives)[compIdx]
                            = inverse * coefficients[compIdx].derivative(pressureVar);
                    }
                }
            }
        }

        // The component properties and equation of state of a reservoir EOS region.
        struct EosRegion {
            std::vector<ComponentParam> components;
            std::vector<Scalar> interaction_coefficients;
            EOSType eos_type = EOSType::PR;
        };

        // Every reservoir EOS region; a fluid system set up without a deck has one.
        static std::vector<EosRegion> eos_regions_;
        static bool eos_type_from_deck_;
        static std::array<Scalar, 5> lbc_coefficients_;
        static std::shared_ptr<WaterPvt> waterPvt_;

    public:
        static std::string printComponentParams() {
            std::string result = "Components Information:\n";
            for (const auto& param : eos_regions_.front().components) {
                result += fmt::format("Name: {}\n", param.name);
                result += fmt::format("Molar Mass: {} kg/mol\n", param.molar_mass);
                result += fmt::format("Critical Temperature: {} K\n", param.critic_temp);
                result += fmt::format("Critical Pressure: {} Pascal\n", param.critic_pres);
                result += fmt::format("Critical Volume: {} m^3/kmol\n", param.critic_vol);
                result += fmt::format("Acentric Factor: {}\n", param.acentric_factor);
                result += "---------------------------------\n";
            }
            return result;
        }
    };

    template <class Scalar, int NumComp, bool enableWater>
    std::vector<typename GenericOilGasWaterFluidSystem<Scalar, NumComp, enableWater>::EosRegion>
    GenericOilGasWaterFluidSystem<Scalar, NumComp, enableWater>::eos_regions_(1);

    template <class Scalar, int NumComp, bool enableWater>
    bool
    GenericOilGasWaterFluidSystem<Scalar, NumComp, enableWater>::eos_type_from_deck_ = false;

    template <class Scalar, int NumComp, bool enableWater>
    std::array<Scalar, 5>
    GenericOilGasWaterFluidSystem<Scalar, NumComp, enableWater>::lbc_coefficients_ =
        ViscosityModel::defaultLBCCoefficients();

    template <class Scalar, int NumComp, bool enableWater>
    std::shared_ptr<WaterPvtMultiplexer<Scalar> >
    GenericOilGasWaterFluidSystem<Scalar, NumComp, enableWater>::waterPvt_;

}
#endif // OPM_GENERIC_OIL_GAS_WATER_FLUIDSYSTEM_HPP
