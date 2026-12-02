// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
/*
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
#ifndef CUBIC_EOS_PARAMS_HPP
#define CUBIC_EOS_PARAMS_HPP

#include <opm/common/ErrorMacros.hpp>
#include <opm/common/Exceptions.hpp>

#include <opm/material/Constants.hpp>
#include <opm/material/common/MathToolbox.hpp>
#include <opm/material/common/Valgrind.hpp>
#include <opm/material/densead/Evaluation.hpp>

#include <opm/input/eclipse/EclipseState/Compositional/CompositionalConfig.hpp>

#include <opm/material/eos/PRParams.hpp>
#include <opm/material/eos/RKParams.hpp>
#include <opm/material/eos/SRKParams.hpp>

#include <array>
#include <cmath>
#include <type_traits>

#include <fmt/format.h>

namespace Opm
{

/*!
 * \brief The parameters of a two-parameter cubic equation of state for one
 *        phase: the pure-component \f$A_i\f$, \f$B_i\f$, \f$A_{ij}\f$ and
 *        volume-translation factors, which depend on temperature and pressure
 *        only, and the mixture \f$A\f$, \f$B\f$, which also depend on the
 *        phase composition.
 *
 * \tparam Scalar The type of the mixture parameters.
 * \tparam PureScalar The type of the pure-component parameters: Scalar, or a
 *         plain floating-point type where Scalar carries derivatives in the
 *         composition only, at a constant temperature and pressure, so that
 *         the parameters do not carry derivatives that are zero.
 */
template <class Scalar, class FluidSystem, unsigned phaseIdx, class PureScalar = Scalar>
class CubicEOSParams
{
    static_assert(std::is_same_v<PureScalar, Scalar> || std::is_floating_point_v<PureScalar>,
                  "The pure-component parameters are of the mixture type or plain numbers");

    enum { numComponents = FluidSystem::numComponents };

    static constexpr Scalar R = Constants<Scalar>::R;

    using EOSType = CompositionalConfig::EOSType;
    using PR = Opm::PRParams<Scalar, FluidSystem>;
    using RK = Opm::RKParams<Scalar, FluidSystem>;
    using SRK = Opm::SRKParams<Scalar, FluidSystem>;

public:

    void setEOSType(const EOSType eos_type)
    {
        EosType_= eos_type;
        pureUpToDate_ = false;
    }

    //! Select the reservoir EOS region whose component properties are used.
    void setEosRegionIndex(const unsigned eosRegionIdx)
    {
        eosRegionIdx_ = eosRegionIdx;
        pureUpToDate_ = false;
    }

    /*!
     * \brief The pure-component parameters \f$A_i\f$, \f$B_i\f$, the mixing
     *        matrix \f$A_{ij}\f$ and the volume-translation factors
     *        \f$\exp(-s_i B_i)\f$ at a temperature and pressure.
     *
     * They depend on temperature and pressure only. A call at the
     * temperature and pressure of the last completed one keeps them, so the
     * composition updates of a flash, which share its temperature and
     * pressure, compute them once.
     */
    void updatePure(PureScalar temperature, PureScalar pressure)
    {
        Valgrind::CheckDefined(temperature);
        Valgrind::CheckDefined(pressure);

        if (pureIsCurrent(temperature, pressure)) {
            return;
        }
        pureUpToDate_ = false;

        bool computed = false;
        if constexpr (!std::is_floating_point_v<PureScalar>) {
            computed = updatePureNarrow_(temperature, pressure);
        }
        if (!computed) {
            computePure_(temperature, pressure, EosType_, eosRegionIdx_,
                         Ai_, Bi_, aCache_, translation_);
        }

        // The SSHIFT coefficients of the region, read once with the parameters.
        for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
            volumeShift_[compIdx] = FluidSystem::volumeShift(compIdx, eosRegionIdx_);
        }

        pureTemperature_ = temperature;
        purePressure_ = pressure;
        pureUpToDate_ = true;
    }

    /*!
     * \brief Whether the pure-component parameters are those of this
     *        temperature and pressure.
     */
    bool pureIsCurrent(const PureScalar& temperature, const PureScalar& pressure) const
    {
        return pureUpToDate_ && temperature == pureTemperature_ && pressure == purePressure_;
    }

    /*!
     * \brief Takes the pure-component parameters of another phase when that
     *        phase holds them for this temperature, pressure, equation of
     *        state and EOS region; they do not depend on the phase, nor on
     *        the type of the mixture parameters.
     *
     * \return Whether they were taken.
     */
    template <class OtherScalar, unsigned otherPhaseIdx>
    bool takePure(const CubicEOSParams<OtherScalar, FluidSystem, otherPhaseIdx, PureScalar>& other,
                  const PureScalar& temperature,
                  const PureScalar& pressure)
    {
        if (!other.pureUpToDate_ || other.EosType_ != EosType_
            || other.eosRegionIdx_ != eosRegionIdx_
            || !(temperature == other.pureTemperature_) || !(pressure == other.purePressure_)) {
            return false;
        }
        Ai_ = other.Ai_;
        Bi_ = other.Bi_;
        aCache_ = other.aCache_;
        translation_ = other.translation_;
        volumeShift_ = other.volumeShift_;
        pureTemperature_ = other.pureTemperature_;
        purePressure_ = other.purePressure_;
        pureUpToDate_ = true;
        return true;
    }

    template <class FluidState>
    void updateMix(const FluidState& fs)
    {
        using FlashEval = typename FluidState::ValueType;

        // The mole fractions limited to [0, 1], once per component.
        std::array<FlashEval, numComponents> x;
        for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
            const FlashEval moleFrac = fs.moleFraction(phaseIdx, compIdx);
            x[compIdx] = max(0.0, min(1.0, moleFrac));
            Valgrind::CheckDefined(x[compIdx]);
        }

        FlashEval newA = 0;
        FlashEval newB = 0;
        for (unsigned compIIdx = 0; compIIdx < numComponents; ++compIIdx) {
            const FlashEval& xi = x[compIIdx];

            for (unsigned compJIdx = 0; compJIdx < numComponents; ++compJIdx) {
                // Calculate A
                newA +=  xi * x[compJIdx] * aCache_[compIIdx][compJIdx];
            }

            // Calculate B
            newB += max(0.0, xi) * Bi(compIIdx);
        }

        // check once after the double loop rather than on every accumulation step
        if (!std::isfinite(scalarValue(newA)) || !std::isfinite(scalarValue(newB))) {
            OPM_THROW(NumericalProblem,
                      fmt::format("CubicEOSParams::updateMix: non-finite mixture parameters "
                                  "for phase {} (A = {}, B = {}); typically a diverged "
                                  "composition update feeding the EoS",
                                  phaseIdx, scalarValue(newA), scalarValue(newB)));
        }

        // assign A and B
        setA(decay<Scalar>(newA));
        setB(decay<Scalar>(newB));
        Valgrind::CheckDefined(A());
        Valgrind::CheckDefined(B());
    }

    template <class FluidState>
    void updateSingleMoleFraction(const FluidState& fs,
                                  unsigned /*compIdx*/)
    {
        updateMix(fs);
    }

    PureScalar aCache(unsigned compIIdx, unsigned compJIdx ) const
    {
        return aCache_[compIIdx][compJIdx];
    }

    void setAi(PureScalar value, unsigned compIdx)
    {
        Ai_[compIdx] = value;
        pureUpToDate_ = false;
    }

    void setBi(PureScalar value, unsigned compIdx)
    {
        Bi_[compIdx] = value;
        pureUpToDate_ = false;
    }

    /*!
     * \brief The volume-translation factor \f$\exp(-s_i B_i)\f$ of a
     *        component's fugacity coefficient (SSHIFT \f$s_i\f$), as of the
     *        last updatePure().
     */
    PureScalar volumeTranslationFactor(unsigned compIdx) const
    {
        return translation_[compIdx];
    }

    /*!
     * \brief The SSHIFT coefficient \f$s_i\f$ of a component in the EOS
     *        region, as of the last updatePure().
     */
    auto volumeShift(unsigned compIdx) const
    {
        return volumeShift_[compIdx];
    }

    PureScalar Ai(unsigned compIdx) const
    {
        return Ai_[compIdx];
    }

    PureScalar Bi(unsigned compIdx) const
    {
        return Bi_[compIdx];
    }

    void setA(Scalar value)
    {
        A_ = value;
    }

    void setB(Scalar value)
    {
        B_ = value;
    }

    Scalar A() const
    {
        return A_;
    }

    Scalar B() const
    {
        return B_;
    }

    Scalar m1() const
    {
        switch (EosType_) {
            case EOSType::PRCORR:
            case EOSType::PR:
                return PR::calcm1();
            case EOSType::RK:
                return RK::calcm1();
            case EOSType::SRK:
                return SRK::calcm1();
            default:
                throwEosTypeNotImplemented_();
        }
    }

    Scalar m2() const
    {
        switch (EosType_) {
            case EOSType::PRCORR:
            case EOSType::PR:
                return PR::calcm2();
            case EOSType::RK:
                return RK::calcm2();
            case EOSType::SRK:
                return SRK::calcm2();
            default:
                throwEosTypeNotImplemented_();
        }
    }

protected:
    std::array<PureScalar, numComponents> Ai_;
    std::array<PureScalar, numComponents> Bi_;
    Scalar A_;
    Scalar B_;
    std::array<std::array<PureScalar, numComponents>, numComponents> aCache_;
    std::array<PureScalar, numComponents> translation_;
    std::array<std::remove_cvref_t<decltype(FluidSystem::volumeShift(0u, 0u))>, numComponents>
        volumeShift_{};

    EOSType EosType_;
    unsigned eosRegionIdx_{0};

    // The temperature and pressure of the last completed updatePure().
    PureScalar pureTemperature_;
    PureScalar purePressure_;
    bool pureUpToDate_ = false;

private:
    /*!
     * \brief The pure-component parameters, the mixing matrix and the
     *        translation factors at a temperature and pressure, computed in
     *        the evaluation type of the arguments.
     */
    template <class Eval>
    static void computePure_(const Eval& temperature,
                             const Eval& pressure,
                             const EOSType eosType,
                             const unsigned eosRegionIdx,
                             std::array<Eval, numComponents>& Ai,
                             std::array<Eval, numComponents>& Bi,
                             std::array<std::array<Eval, numComponents>, numComponents>& aCache,
                             std::array<Eval, numComponents>& translation)
    {
        // calculate Ai and Bi
        for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
            Eval pr = pressure / FluidSystem::criticalPressure(compIdx, eosRegionIdx);
            Eval Tr = temperature / FluidSystem::criticalTemperature(compIdx, eosRegionIdx);
            Eval OmegaA = OmegaA_<Eval>(eosType, temperature, compIdx, eosRegionIdx);
            Eval OmegaB = OmegaB_<Eval>(eosType);
            // OMEGAA and OMEGAB replace the constants of the equation per component.
            // Fluid systems without support for them keep the constants.
            if (const auto omegaA = FluidSystem::omegaA(compIdx, eosRegionIdx)) {
                OmegaA *= *omegaA / constantOmegaA_(eosType);
            }
            if (const auto omegaB = FluidSystem::omegaB(compIdx, eosRegionIdx)) {
                OmegaB = *omegaB;
            }

            Eval newA = OmegaA * pr / (Tr * Tr);
            Eval newB = OmegaB * pr / Tr;
            if (!std::isfinite(scalarValue(newA)) || !std::isfinite(scalarValue(newB))) {
                OPM_THROW(NumericalProblem,
                          "CubicEOSParams::updatePure: non-finite pure-component EoS "
                          "parameter (check the temperature/pressure input)");
            }

            Ai[compIdx] = newA;
            Bi[compIdx] = newB;
            Valgrind::CheckDefined(Ai[compIdx]);
            Valgrind::CheckDefined(Bi[compIdx]);
        }

        // Update Aij. A_ij is symmetric, since A_i A_j = A_j A_i in floating
        // point too.
        for (unsigned compIIdx = 0; compIIdx < numComponents; ++ compIIdx) {
            for (unsigned compJIdx = compIIdx; compJIdx < numComponents; ++ compJIdx) {
                // interaction coefficient as given in SPE5
                Eval Psi = FluidSystem::interactionCoefficient(compIIdx, compJIdx, eosRegionIdx);

                aCache[compIIdx][compJIdx] = sqrt(Ai[compIIdx] * Ai[compJIdx]) * (1 - Psi);
                aCache[compJIdx][compIIdx] = aCache[compIIdx][compJIdx];
            }
        }

        // The SSHIFT factor of the fugacity coefficients, exp(-s_i B_i); on
        // values, exactly one without a shift. With derivatives the
        // exponential stays, so their signed zeros are kept.
        for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
            translation[compIdx]
                = translationFactor(FluidSystem::volumeShift(compIdx, eosRegionIdx), Bi[compIdx]);
        }
    }

public:
    /*!
     * \brief The SSHIFT factor \f$\exp(-s_i B_i)\f$ of a component's fugacity
     *        coefficient from its shift \f$s_i\f$ and \f$B_i\f$; on values,
     *        exactly one without a shift.
     */
    template <class Eval, class Shift>
    static Eval translationFactor(const Shift& shift, const Eval& Bi)
    {
        if constexpr (std::is_floating_point_v<Eval>) {
            if (shift == 0) {
                return 1.0;
            }
        }
        return exp(-shift * Bi);
    }

    /*!
     * \brief The pure-component parameters A_i, B_i, A_ij and the volume
     *        translation factors of a region at a temperature and pressure,
     *        as updatePure() computes them, in the evaluation type of the
     *        arguments (with automatic derivatives, also their derivatives).
     */
    template <class Eval>
    static void pureParameters(const Eval& temperature,
                               const Eval& pressure,
                               const EOSType eosType,
                               const unsigned eosRegionIdx,
                               std::array<Eval, numComponents>& Ai,
                               std::array<Eval, numComponents>& Bi,
                               std::array<std::array<Eval, numComponents>, numComponents>& aCache,
                               std::array<Eval, numComponents>& translation)
    {
        computePure_(temperature, pressure, eosType, eosRegionIdx, Ai, Bi, aCache, translation);
    }

private:

    /*!
     * \brief computePure_() on an evaluation with only the derivatives that
     *        temperature and pressure carry.
     *
     * The parameters depend on temperature and pressure only. Automatic
     * differentiation computes each derivative from the same derivative of
     * its arguments, with the same operations as the value, so where
     * temperature and pressure carry at most two nonzero derivatives (one
     * phase pressure, or none inside the composition Newton), the
     * parameters computed on an evaluation with just those two have the
     * values and derivatives of the full evaluation, and zero for the rest.
     *
     * \return Whether they were computed: false with more derivatives.
     */
    bool updatePureNarrow_(const PureScalar& temperature, const PureScalar& pressure)
    {
        if constexpr (requires { temperature.derivative(0); temperature.size(); }) {
            constexpr int maxDerivatives = 2;
            std::array<int, maxDerivatives> slot{};
            int numDerivatives = 0;
            for (int i = 0; i < temperature.size(); ++i) {
                if (temperature.derivative(i) != 0.0 || pressure.derivative(i) != 0.0) {
                    if (numDerivatives == maxDerivatives) {
                        return false;
                    }
                    slot[numDerivatives++] = i;
                }
            }
            if (numDerivatives <= 1) {
                updatePureNarrow_<1>(temperature, pressure, slot, numDerivatives);
            } else {
                updatePureNarrow_<maxDerivatives>(temperature, pressure, slot, numDerivatives);
            }
            return true;
        }
        else {
            return false;
        }
    }

    //! computePure_() on an evaluation with numNarrow derivatives, those of
    //! the slots of the full evaluation given.
    template <int numNarrow, class Slots>
    void updatePureNarrow_(const PureScalar& temperature,
                           const PureScalar& pressure,
                           const Slots& slot,
                           const int numDerivatives)
    {
        using Value = std::remove_cvref_t<decltype(scalarValue(temperature))>;
        using Narrow = DenseAd::Evaluation<Value, numNarrow>;
        Narrow narrowTemperature(scalarValue(temperature));
        Narrow narrowPressure(scalarValue(pressure));
        for (int k = 0; k < numDerivatives; ++k) {
            narrowTemperature.setDerivative(k, temperature.derivative(slot[k]));
            narrowPressure.setDerivative(k, pressure.derivative(slot[k]));
        }
        std::array<Narrow, numComponents> Ai, Bi, translation;
        std::array<std::array<Narrow, numComponents>, numComponents> aCache;
        computePure_(narrowTemperature, narrowPressure, EosType_, eosRegionIdx_,
                     Ai, Bi, aCache, translation);
        const auto widen = [&slot, numDerivatives](const Narrow& narrow) {
            PureScalar wide(narrow.value());
            for (int k = 0; k < numDerivatives; ++k) {
                wide.setDerivative(slot[k], narrow.derivative(k));
            }
            return wide;
        };
        for (unsigned i = 0; i < numComponents; ++i) {
            Ai_[i] = widen(Ai[i]);
            Bi_[i] = widen(Bi[i]);
            translation_[i] = widen(translation[i]);
            for (unsigned j = 0; j < numComponents; ++j) {
                aCache_[i][j] = widen(aCache[i][j]);
            }
        }
    }

    template <class Eval>
    static Eval OmegaA_(const EOSType eosType, const Eval& temperature, unsigned compIdx,
                        const unsigned eosRegionIdx)
    {
        using PRE = Opm::PRParams<Eval, FluidSystem>;
        using RKE = Opm::RKParams<Eval, FluidSystem>;
        using SRKE = Opm::SRKParams<Eval, FluidSystem>;
        switch (eosType) {
            case EOSType::PRCORR:
                return PRE::calcOmegaA(temperature, compIdx, eosRegionIdx, /*modified=*/true);
            case EOSType::PR:
                return PRE::calcOmegaA(temperature, compIdx, eosRegionIdx, /*modified=*/false);
            case EOSType::RK:
                return RKE::calcOmegaA(temperature, compIdx, eosRegionIdx);
            case EOSType::SRK:
                return SRKE::calcOmegaA(temperature, compIdx, eosRegionIdx);
            default:
                throwEosTypeNotImplemented_();
        }
    }

    template <class Eval>
    static Eval OmegaB_(const EOSType eosType)
    {
        using PRE = Opm::PRParams<Eval, FluidSystem>;
        using RKE = Opm::RKParams<Eval, FluidSystem>;
        using SRKE = Opm::SRKParams<Eval, FluidSystem>;
        switch (eosType) {
            case EOSType::PRCORR:
            case EOSType::PR:
                return PRE::calcOmegaB();
            case EOSType::RK:
                return RKE::calcOmegaB();
            case EOSType::SRK:
                return SRKE::calcOmegaB();
            default:
                throwEosTypeNotImplemented_();
        }
    }

    //! \brief The \f$\Omega_a\f$ that OmegaA_() includes, before temperature scaling.
    static double constantOmegaA_(const EOSType eosType)
    {
        switch (eosType) {
        case EOSType::PRCORR:
        case EOSType::PR:
            return PR::omegaA();
        case EOSType::RK:
            return RK::omegaA();
        case EOSType::SRK:
            return SRK::omegaA();
        default:
            throwEosTypeNotImplemented_();
        }
    }

    // The switches over the equation of state are evaluated for every phase
    // update; their throw is kept out of line so that they inline.
    [[noreturn, gnu::noinline, gnu::cold]]
    static void throwEosTypeNotImplemented_()
    {
        throw std::runtime_error("EOS type not implemented!");
    }

    template <class, class, unsigned, class>
    friend class CubicEOSParams;
};  // class CubicEOSParams

}  // namespace Opm

#endif
