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
 * \brief The host side of PTFlashKernel.hpp: the kernel's parameter struct
 *        from a reservoir EOS region of a fluid system, the PTFlashMethod
 *        and EOS type in the kernel's terms, and Solver, a class with
 *        PTFlash::solve()'s interface on the kernel.
 */
#ifndef OPM_PTFLASH_KERNEL_HOST_HPP
#define OPM_PTFLASH_KERNEL_HOST_HPP

#include <opm/material/constraintsolvers/PTFlashKernel.hpp>
#include <opm/material/constraintsolvers/PTFlashMethod.hpp>

#include <opm/common/Exceptions.hpp>
#include <opm/input/eclipse/EclipseState/Compositional/CompositionalConfig.hpp>
#include <opm/material/common/MathToolbox.hpp>

#include <stdexcept>
#include <string>
#include <type_traits>

namespace Opm::PTFlashKernel {

inline Eos eosFrom(CompositionalConfig::EOSType eos_type)
{
    using EOSType = CompositionalConfig::EOSType;
    switch (eos_type) {
    case EOSType::PR:
        return Eos::PR;
    case EOSType::PRCORR:
        return Eos::PRCORR;
    case EOSType::SRK:
        return Eos::SRK;
    case EOSType::RK:
        return Eos::RK;
    default:
        throw std::runtime_error("PTFlashKernel: EOS type not implemented");
    }
}

inline Method methodFrom(PTFlashMethod method)
{
    switch (method) {
    case PTFlashMethod::Ssi:
        return Method::Ssi;
    case PTFlashMethod::Newton:
        return Method::Newton;
    case PTFlashMethod::SsiNewton:
        return Method::SsiNewton;
    }
    throw std::runtime_error("PTFlashKernel: unknown method");
}

/*!
 * \brief The kernel's parameters of a reservoir EOS region, from the static
 *        data of a fluid system (GenericOilGasWaterFluidSystem or one with
 *        its interface), with the values CubicEOSParams uses: the
 *        region's equation of state, the per-component OMEGAA as a factor
 *        on the equation's own Omega_a, OMEGAB or the equation's own, and
 *        the volume shift.
 *
 * \param eosRegionIdx The reservoir EOS region, as PTFlash takes it.
 */
template <class Scalar, class FluidSystem>
Parameters<Scalar, FluidSystem::numComponents>
makeParameters(const unsigned eosRegionIdx)
{
    constexpr int N = FluidSystem::numComponents;
    Parameters<Scalar, N> params;
    params.eos = eosFrom(FluidSystem::eosType(eosRegionIdx));
    const Scalar constant_a = detail::constantOmegaA<Scalar>(params.eos);
    const Scalar constant_b = detail::constantOmegaB<Scalar>(params.eos);
    for (int i = 0; i < N; ++i) {
        params.criticalTemperature[i] = FluidSystem::criticalTemperature(i, eosRegionIdx);
        params.criticalPressure[i] = FluidSystem::criticalPressure(i, eosRegionIdx);
        params.acentricFactor[i] = FluidSystem::acentricFactor(i, eosRegionIdx);
        params.criticalVolume[i] = FluidSystem::criticalVolume(i, eosRegionIdx);
        params.volumeShift[i] = FluidSystem::volumeShift(i, eosRegionIdx);
        params.omegaAScale[i] = 1.0;
        params.omegaB[i] = constant_b;
        if (const auto omega_a = FluidSystem::omegaA(i, eosRegionIdx)) {
            params.omegaAScale[i] = *omega_a / constant_a;
        }
        if (const auto omega_b = FluidSystem::omegaB(i, eosRegionIdx)) {
            params.omegaB[i] = *omega_b;
        }
        for (int j = 0; j < N; ++j) {
            params.interaction[i][j]
                = i == j ? Scalar(0.0) : FluidSystem::interactionCoefficient(i, j, eosRegionIdx);
        }
    }
    return params;
}

/*!
 * \brief PTFlash::solve() on the kernel, for a caller that swaps the flash
 *        class: the flash of a fluid state whose pressure and composition
 *        carry derivatives, with the derivatives of L, x and y in the same
 *        variables.
 *
 * As PTFlash::solve(): the cold or warm start from the state's K and L, the
 * phase compositions and L (with derivatives) written back, and K = y / x
 * for a split. A failed flash throws NumericalProblem. The kernel's
 * derivative pass is isothermal and for one pressure: a temperature with
 * derivatives or different phase pressures throw std::invalid_argument.
 * The kernel's parameters are built from the EOS region in each call.
 */
template <class Scalar, class FluidSystem>
class Solver
{
    static constexpr int N = FluidSystem::numComponents;
    static constexpr int oil = FluidSystem::oilPhaseIdx;
    static constexpr int gas = FluidSystem::gasPhaseIdx;

    template <class Evaluation>
    static constexpr int numDerivatives()
    {
        if constexpr (std::is_floating_point_v<Evaluation>) {
            return 0;
        }
        else {
            return Evaluation::numVars;
        }
    }

public:
    template <class FluidState>
    static bool solve(FluidState& fluid_state,
                      PTFlashMethod method,
                      Scalar tolerance,
                      const unsigned eosRegionIdx,
                      int /*verbosity*/ = 0)
    {
        using Evaluation = typename FluidState::ValueType;
        constexpr int Md = numDerivatives<Evaluation>();
        const auto& p = fluid_state.pressure(oil);
        if (Opm::getValue(fluid_state.pressure(gas)) != Opm::getValue(p)) {
            throw std::invalid_argument("PTFlashKernel::Solver: the phase pressures differ");
        }
        if constexpr (Md > 0) {
            const auto& T = fluid_state.temperature(0);
            for (int k = 0; k < Md; ++k) {
                if (T.derivative(k) != 0.0 || fluid_state.pressure(gas).derivative(k) != p.derivative(k)) {
                    throw std::invalid_argument("PTFlashKernel::Solver: a thermal state, or phase pressures "
                                                "with different derivatives");
                }
            }
        }
        const auto params = makeParameters<Scalar, FluidSystem>(eosRegionIdx);
        Settings<Scalar> settings;
        settings.method = methodFrom(method);
        settings.tolerance = tolerance;
        Vec<Scalar, N> z;
        Vec<Scalar, N> K;
        for (int c = 0; c < N; ++c) {
            z[c] = Opm::getValue(fluid_state.moleFraction(c));
            K[c] = Opm::getValue(fluid_state.K(c));
        }
        const Scalar pv = Opm::getValue(p);
        const Scalar Tv = Opm::getValue(fluid_state.temperature(0));
        const Scalar L0 = Opm::getValue(fluid_state.L());
        Answer<Scalar, N> answer;
        Vec<Vec<Scalar, (Md > 0 ? Md : 1)>, 2 * N + 1> d;
        if constexpr (Md > 0) {
            Vec<Vec<Scalar, N + 1>, Md> directions;
            for (int k = 0; k < Md; ++k) {
                directions[k][0] = p.derivative(k);
                for (int c = 0; c < N; ++c) {
                    directions[k][1 + c] = fluid_state.moleFraction(c).derivative(k);
                }
            }
            answer = flash(params, pv, Tv, z, K, L0, settings, directions, d);
        }
        else {
            answer = flash(params, pv, Tv, z, K, L0, settings);
        }
        if (answer.status != Status::ok) {
            throw NumericalProblem("PTFlashKernel::Solver: the flash failed (status "
                                   + std::to_string(static_cast<int>(answer.status)) + ")");
        }
        const auto withDerivatives = [&d](Scalar value, int row) {
            Evaluation e = value;
            if constexpr (Md > 0) {
                for (int k = 0; k < Md; ++k) {
                    e.setDerivative(k, d[row][k]);
                }
            }
            else {
                (void)d;
                (void)row;
            }
            return e;
        };
        for (int c = 0; c < N; ++c) {
            fluid_state.setMoleFraction(oil, c, withDerivatives(answer.x[c], c));
            fluid_state.setMoleFraction(gas, c, withDerivatives(answer.y[c], N + c));
            if (!answer.singlePhase) {
                fluid_state.setKvalue(c, answer.y[c] / answer.x[c]);
            }
        }
        fluid_state.setLvalue(answer.singlePhase ? Evaluation(answer.L) : withDerivatives(answer.L, 2 * N));
        return answer.singlePhase;
    }
};

} // namespace Opm::PTFlashKernel

#endif // OPM_PTFLASH_KERNEL_HOST_HPP
