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
 * \brief The optional, approximate speed-ups of PTFlash, all off by default.
 */
#ifndef OPM_PTFLASH_APPROXIMATIONS_HPP
#define OPM_PTFLASH_APPROXIMATIONS_HPP

#include <cstdlib>
#include <string>

namespace Opm {

/*!
 * \brief The optional speed-ups of PTFlash that give approximate answers,
 *        read once per process.
 *
 * Everything is off by default: the flash is then the flash without these
 * options, bit for bit. get() reads the environment at its first call; a
 * program can also set the fields of get() before its first flash.
 *
 * | variable | values | default | what it does |
 * |---|---|---|---|
 * | OPM_FLASH_BYPASS | 0, 1 | 0 | stability bypass near a decisively stable state, see PTFlash |
 * | OPM_FLASH_APPROX_STATS | 0, 1 | 0 | what the options did, on stderr at exit |
 */
struct PTFlashApproximations
{
    //! A single-phase state near a reference state whose stability test was
    //! decisive stays single-phase without a test (the critical distance of
    //! MultiComponentFlash.jl).
    bool stabilityBypass = false;
    //! Report what the options did on stderr.
    bool printStatistics = false;

    static PTFlashApproximations& get()
    {
        static PTFlashApproximations settings = fromEnvironment();
        return settings;
    }

    static PTFlashApproximations fromEnvironment()
    {
        PTFlashApproximations settings;
        const auto read = [](const char* name) -> std::string {
            const char* value = std::getenv(name);
            return value ? std::string(value) : std::string();
        };
        settings.stabilityBypass = read("OPM_FLASH_BYPASS") == "1";
        settings.printStatistics = read("OPM_FLASH_APPROX_STATS") == "1";
        return settings;
    }
};

} // namespace Opm

#endif // OPM_PTFLASH_APPROXIMATIONS_HPP
