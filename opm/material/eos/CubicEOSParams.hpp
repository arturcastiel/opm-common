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

#include <opm/input/eclipse/EclipseState/Compositional/CompositionalConfig.hpp>

#include <opm/material/eos/PRParams.hpp>
#include <opm/material/eos/RKParams.hpp>
#include <opm/material/eos/SRKParams.hpp>

#include <cmath>
#include <stdexcept>
#include <string>
#include <type_traits>

#include <fmt/format.h>

namespace Opm
{

namespace CubicEOSDetail {

//! The number of derivatives of a value type: none for a plain number.
template <class Value>
constexpr int numDerivatives()
{
    if constexpr (std::is_floating_point_v<Value>) {
        return 0;
    }
    else {
        return Value::numVars;
    }
}

/*!
 * \brief A pure-component parameter where it meets the mixture type
 *        \p Scalar: a plain number stays plain, and an evaluation in the
 *        first variables of \p Scalar takes zero derivatives in the others.
 */
template <class Scalar, class PureScalar>
auto lift(const PureScalar& value)
{
    if constexpr (std::is_same_v<Scalar, PureScalar> || std::is_floating_point_v<PureScalar>) {
        return value;
    }
    else {
        static_assert(numDerivatives<PureScalar>() < numDerivatives<Scalar>());
        Scalar result(value.value());
        for (int idx = 0; idx < numDerivatives<PureScalar>(); ++idx) {
            result.setDerivative(idx, value.derivative(idx));
        }
        return result;
    }
}

/*!
 * \brief The pressure or the temperature in the type of the pure-component
 *        parameters, which keeps the first derivatives of \p value only.
 *
 * \throws std::logic_error where a derivative it drops is not zero.
 */
template <class PureScalar, class Scalar>
PureScalar narrow(const Scalar& value)
{
    if constexpr (std::is_same_v<Scalar, PureScalar>) {
        return value;
    }
    else {
        constexpr int kept = numDerivatives<PureScalar>();
        static_assert(kept < numDerivatives<Scalar>());
        for (int idx = kept; idx < numDerivatives<Scalar>(); ++idx) {
            if (value.derivative(idx) != 0.0) {
                throw std::logic_error("The pure-component parameters of the equation of state "
                                       "cannot carry a derivative of the pressure or the "
                                       "temperature in variable "
                                       + std::to_string(idx));
            }
        }
        PureScalar result(value.value());
        if constexpr (kept > 0) {
            for (int idx = 0; idx < kept; ++idx) {
                result.setDerivative(idx, value.derivative(idx));
            }
        }
        return result;
    }
}

} // namespace CubicEOSDetail

/*!
 * \brief The parameters of a two-parameter cubic equation of state for one
 *        phase: the pure-component \f$A_i\f$, \f$B_i\f$ and
 *        \f$A_{ij}\f$, which depend on the pressure and the temperature
 *        only, and the mixture \f$A\f$, \f$B\f$, which also depend on the
 *        phase composition.
 *
 * \tparam Scalar The type of the mixture parameters.
 * \tparam PureScalar The type of the pure-component parameters, so that
 *         they do not carry the derivatives they cannot have: a plain
 *         floating-point type where Scalar carries automatic derivatives in
 *         the composition only, at a constant pressure and temperature; an
 *         evaluation in the first variables of Scalar where those are the
 *         pressure [and the temperature], see CubicEOSDetail::lift().
 */
template <class Scalar, class FluidSystem, unsigned phaseIdx, class PureScalar = Scalar>
class CubicEOSParams
{
    enum { numComponents = FluidSystem::numComponents };

    static constexpr Scalar R = Constants<Scalar>::R;

    using EOSType = CompositionalConfig::EOSType;
    using PR = Opm::PRParams<PureScalar, FluidSystem>;
    using RK = Opm::RKParams<PureScalar, FluidSystem>;
    using SRK = Opm::SRKParams<PureScalar, FluidSystem>;

public:

    void setEOSType(const EOSType eos_type)
    {
        EosType_= eos_type;
    }

    //! Select the reservoir EOS region whose component properties are used.
    void setEosRegionIndex(const unsigned eosRegionIdx)
    {
        eosRegionIdx_ = eosRegionIdx;
    }

    void updatePure(PureScalar temperature, PureScalar pressure)
    {
        Valgrind::CheckDefined(temperature);
        Valgrind::CheckDefined(pressure);

        // calculate Ai and Bi
        for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
            PureScalar pr = pressure / FluidSystem::criticalPressure(compIdx, eosRegionIdx_);
            PureScalar Tr = temperature / FluidSystem::criticalTemperature(compIdx, eosRegionIdx_);
            PureScalar OmegaA = OmegaA_(temperature, compIdx);
            PureScalar OmegaB = OmegaB_();
            // OMEGAA and OMEGAB replace the constants of the equation per component.
            // Fluid systems without support for them keep the constants.
            if (const auto omegaA = FluidSystem::omegaA(compIdx, eosRegionIdx_)) {
                OmegaA *= *omegaA / constantOmegaA_();
            }
            if (const auto omegaB = FluidSystem::omegaB(compIdx, eosRegionIdx_)) {
                OmegaB = *omegaB;
            }

            PureScalar newA = OmegaA * pr / (Tr * Tr);
            PureScalar newB = OmegaB * pr / Tr;
            if (!std::isfinite(scalarValue(newA)) || !std::isfinite(scalarValue(newB))) {
                OPM_THROW(NumericalProblem,
                          "CubicEOSParams::updatePure: non-finite pure-component EoS "
                          "parameter (check the temperature/pressure input)");
            }

            setAi(newA, compIdx);
            setBi(newB, compIdx);
            Valgrind::CheckDefined(Ai(compIdx));
            Valgrind::CheckDefined(Bi(compIdx));
        }

        // Update Aij
        updateACache_();

    }

    template <class FluidState>
    void updateMix(const FluidState& fs)
    {
        using FlashEval = typename FluidState::ValueType;

        FlashEval newA = 0;
        FlashEval newB = 0;
        for (unsigned compIIdx = 0; compIIdx < numComponents; ++compIIdx) {
            const FlashEval moleFracI = fs.moleFraction(phaseIdx, compIIdx);
            FlashEval xi = max(0.0, min(1.0, moleFracI));
            Valgrind::CheckDefined(xi);

            for (unsigned compJIdx = 0; compJIdx < numComponents; ++compJIdx) {
                const FlashEval moleFracJ = fs.moleFraction(phaseIdx, compJIdx );
                FlashEval xj = max(0.0, min(1.0, moleFracJ));
                Valgrind::CheckDefined(xj);

                // Calculate A
                newA +=  xi * xj * CubicEOSDetail::lift<Scalar>(aCache_[compIIdx][compJIdx]);
            }

            // Calculate B
            newB += max(0.0, xi) * CubicEOSDetail::lift<Scalar>(Bi(compIIdx));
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
    }

    void setBi(PureScalar value, unsigned compIdx)
    {
        Bi_[compIdx] = value;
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
                return CubicEOSDetail::lift<Scalar>(PR::calcm1());
            case EOSType::RK:
                return CubicEOSDetail::lift<Scalar>(RK::calcm1());
            case EOSType::SRK:
                return CubicEOSDetail::lift<Scalar>(SRK::calcm1());
            default:
                throw std::runtime_error("EOS type not implemented!");
        }
    }

    Scalar m2() const
    {
        switch (EosType_) {
            case EOSType::PRCORR:
            case EOSType::PR:
                return CubicEOSDetail::lift<Scalar>(PR::calcm2());
            case EOSType::RK:
                return CubicEOSDetail::lift<Scalar>(RK::calcm2());
            case EOSType::SRK:
                return CubicEOSDetail::lift<Scalar>(SRK::calcm2());
            default:
                throw std::runtime_error("EOS type not implemented!");
        }
    }

protected:
    std::array<PureScalar, numComponents> Ai_;
    std::array<PureScalar, numComponents> Bi_;
    Scalar A_;
    Scalar B_;
    std::array<std::array<PureScalar, numComponents>, numComponents> aCache_;

    EOSType EosType_;
    unsigned eosRegionIdx_{0};

private:
    void updateACache_()
    {
        for (unsigned compIIdx = 0; compIIdx < numComponents; ++ compIIdx) {
            for (unsigned compJIdx = 0; compJIdx < numComponents; ++ compJIdx) {
                // interaction coefficient as given in SPE5
                PureScalar Psi = FluidSystem::interactionCoefficient(compIIdx, compJIdx, eosRegionIdx_);

                aCache_[compIIdx][compJIdx] = sqrt(Ai(compIIdx) * Ai(compJIdx)) * (1 - Psi);
            }
        }
    }

    PureScalar OmegaA_(PureScalar temperature, unsigned compIdx)
    {
        switch (EosType_) {
            case EOSType::PRCORR:
                return PR::calcOmegaA(temperature, compIdx, eosRegionIdx_, /*modified=*/true);
            case EOSType::PR:
                return PR::calcOmegaA(temperature, compIdx, eosRegionIdx_, /*modified=*/false);
            case EOSType::RK:
                return RK::calcOmegaA(temperature, compIdx, eosRegionIdx_);
            case EOSType::SRK:
                return SRK::calcOmegaA(temperature, compIdx, eosRegionIdx_);
            default:
                throw std::runtime_error("EOS type not implemented!");
        }
    }

    PureScalar OmegaB_()
    {
        switch (EosType_) {
            case EOSType::PRCORR:
            case EOSType::PR:
                return PR::calcOmegaB();
            case EOSType::RK:
                return RK::calcOmegaB();
            case EOSType::SRK:
                return SRK::calcOmegaB();
            default:
                throw std::runtime_error("EOS type not implemented!");
        }
    }

    //! \brief The \f$\Omega_a\f$ that OmegaA_() includes, before temperature scaling.
    PureScalar constantOmegaA_() const
    {
        switch (EosType_) {
        case EOSType::PRCORR:
        case EOSType::PR:
            return PR::omegaA();
        case EOSType::RK:
            return RK::omegaA();
        case EOSType::SRK:
            return SRK::omegaA();
        default:
            throw std::runtime_error("EOS type not implemented!");
        }
    }

};  // class CubicEOSParams

}  // namespace Opm

#endif
