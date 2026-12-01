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
 * \brief A split that substitution leaves unconverged is finished by Newton.
 *
 * C1/C10 (0.9, 0.1) at 393.3 bar and 327.1 K, near the critical point of the
 * mixture, started cold (L = -1) from the ratios of a converged split 4e-7 K
 * away, as the P-H flash starts each isothermal flash. Five substitution
 * steps leave the C10 fugacity ratio 4e-8 from one, above the tolerance of
 * substitution, while Newton's residual, the fugacity differences scaled by
 * the pressure, is already 3e-9. Accepting that start leaves L 1.5e-6 from
 * the converged split. The split of an independent Peng-Robinson flash
 * converged to 1e-14 in ln K has L = 0.490115058. The fluid system with the
 * analytic derivatives of ln phi takes the Newton in the vapour mole numbers;
 * without them the Newton in (x, y, L) runs.
 */
#include "config.h"

#define BOOST_TEST_MODULE PtFlashNewtonAfterSubstitution
#include <boost/test/unit_test.hpp>

#include <opm/material/components/C1.hpp>
#include <opm/material/components/C10.hpp>
#include <opm/material/constraintsolvers/PTFlash.hpp>
#include <opm/material/constraintsolvers/PTFlashMethod.hpp>
#include <opm/material/fluidstates/CompositionalFluidState.hpp>
#include <opm/material/fluidsystems/GenericOilGasWaterFluidSystem.hpp>

#include <array>
#include <cmath>
#include <tuple>

using Scalar = double;
using FluidSystem = Opm::GenericOilGasWaterFluidSystem<Scalar, 2, false>;
constexpr int numComponents = FluidSystem::numComponents;

namespace {

template <class Component>
void registerComponent()
{
    using CompParam = typename FluidSystem::ComponentParam;
    FluidSystem::addComponent(CompParam{Component::name(),
                                        Component::molarMass(),
                                        Component::criticalTemperature(),
                                        Component::criticalPressure(),
                                        Component::criticalVolume(),
                                        Component::acentricFactor()});
}

struct Fixture
{
    Fixture()
    {
        FluidSystem::init();
        registerComponent<Opm::C1<Scalar>>();
        registerComponent<Opm::C10<Scalar>>();
        FluidSystem::setInteractionCoefficients({0.0411});
    }
};

// The same fluid system without the analytic derivatives of ln phi.
struct AutomaticFluidSystem : public FluidSystem
{
    template <class... Args>
    static void fugacityCoefficientsAndDerivatives(Args&&...) = delete;
};

} // anonymous namespace

BOOST_GLOBAL_FIXTURE(Fixture);

using FluidSystems = std::tuple<FluidSystem, AutomaticFluidSystem>;

BOOST_AUTO_TEST_CASE_TEMPLATE(NewtonFinishesUnconvergedSubstitution, System, FluidSystems)
{
    using ScalarFluidState = Opm::CompositionalFluidState<Scalar, System>;
    using Flash = Opm::PTFlash<Scalar, System>;
    constexpr Scalar pressure = 39330508.474576272;
    constexpr std::array<Scalar, numComponents> z{0.9, 0.1};
    constexpr std::array<Scalar, numComponents> K{1.04172343046, 0.690361804562};

    ScalarFluidState fs;
    fs.setPressure(System::oilPhaseIdx, pressure);
    fs.setPressure(System::gasPhaseIdx, pressure);
    fs.setTemperature(327.11864448581349);
    for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
        fs.setMoleFraction(compIdx, z[compIdx]);
        fs.setKvalue(compIdx, K[compIdx]);
    }
    fs.setLvalue(-1.0);

    bool single = true;
    BOOST_REQUIRE_NO_THROW(
        single = Flash::flash_solve_scalar(fs, Opm::PTFlashMethod::SsiNewton, 1e-8,
                                           /*eosRegionIdx=*/0));
    BOOST_REQUIRE(!single);
    // the split of the independent flash
    BOOST_CHECK_SMALL(fs.L() - 0.490115058, 2e-7);
    // equal fugacities, to the tolerance of substitution
    for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
        BOOST_TEST_CONTEXT("component " << compIdx)
        {
            const Scalar ratio = fs.fugacityCoefficient(System::oilPhaseIdx, compIdx)
                * fs.moleFraction(System::oilPhaseIdx, compIdx)
                / (fs.fugacityCoefficient(System::gasPhaseIdx, compIdx)
                   * fs.moleFraction(System::gasPhaseIdx, compIdx));
            BOOST_CHECK_SMALL(ratio - 1.0, 1e-8);
        }
    }
}
