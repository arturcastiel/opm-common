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

#include <algorithm>
#include <cstdlib>
#include <string>

namespace Opm {

//! What the on-demand flash table of PTFlashTable.hpp does for a P-T flash.
enum class PTFlashTableMode {
    Off,         //!< every flash is solved without the table
    Exact,       //!< all-two-phase cells give the start of the split
    Skip,        //!< Exact, and all-single-phase cells answer single-phase
    Approximate, //!< cells with one phase state give the answer
};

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
 * | OPM_FLASH_BYPASS_TOL | t | 100 | bypass windows b / t in z and relative p |
 * | OPM_FLASH_BYPASS_TWIN | w [K] | 0.3 | bypass window w b in T |
 * | OPM_FLASH_OBL | off, exact, skip, approx | off | the table of PTFlashTable, see PTFlashTableMode |
 * | OPM_FLASH_OBL_N | intervals per axis | 32 | the table's resolution |
 * | OPM_FLASH_OBL_NEGATIVE | 0, 1 | 1 | boundary cells from negative-flash vertices |
 * | OPM_FLASH_OBL_MARGIN | ln K error | 0.05 | margin of a single-phase verdict in a boundary cell |
 * | OPM_FLASH_OBL_WARM | 0, 1 | 0 | a split from an earlier flash also starts from the table |
 * | OPM_FLASH_OBL_ACCEPT | tolerance | 0 | approx: largest |ln(f_L/f_V)| of an interpolated split |
 * | OPM_FLASH_OBL_INTERP | multilinear, simplex | by size | interpolation; simplex from four components |
 * | OPM_FLASH_ISAT | tolerance | 0 (off) | in-situ adaptive tabulation of two-phase answers (error of L, x, y), see PTFlash::solve() |
 * | OPM_FLASH_ISAT_R0 | fraction | 0.1 | ISAT: initial trust region, a fraction of the index cell |
 * | OPM_FLASH_APPROX_STATS | 0, 1 | 0 | what the options did, on stderr at exit |
 */
struct PTFlashApproximations
{
    //! A single-phase state near a reference state whose stability test was
    //! decisive stays single-phase without a test (the critical distance of
    //! MultiComponentFlash.jl).
    bool stabilityBypass = false;
    //! The bypass windows: b / bypassTolerance in z and relative p, and
    //! bypassTemperatureWindow b in K, with b the critical distance of the
    //! reference. MultiComponentFlash.jl uses 10 and 10; 100 and 0.3 were
    //! the widest that changed no phase state on the benchmark maps of an
    //! earlier study (10 and 10 changed 44 states).
    double bypassTolerance = 100.0;
    double bypassTemperatureWindow = 0.3;
    //! The on-demand flash table, see PTFlashTable.
    PTFlashTableMode table = PTFlashTableMode::Off;
    int intervals = 32; //!< intervals per axis over the nominal ranges below
    double pressureMin = 1e5; //!< [Pa], the ln p axis
    double pressureMax = 500e5;
    double temperatureMin = 250.0; //!< [K], the 1/T axis
    double temperatureMax = 700.0;
    //! Boundary cells: single-phase vertices next to two-phase ones also
    //! store a negative flash, see PTFlashTable.
    bool negativeFlash = true;
    //! Boundary cells: a state whose interpolated split stays outside
    //! [0, 1] when every ln K is off by this much is single-phase without a
    //! stability test (not in the exact mode).
    double margin = 0.05;
    //! Approximate mode: the largest |ln(f_L / f_V)| a two-phase answer may
    //! have; above it the split is converged from there. Zero: no test.
    double acceptance = 0.0;
    //! Interpolate on the d + 1 vertices of the Kuhn simplex of a state
    //! instead of the 2^d vertices of its cell; by default from d = 5
    //! (four components) on, where a cell has 32 or more vertices.
    enum class Interpolation { Automatic, Multilinear, Simplex };
    Interpolation interpolation = Interpolation::Automatic;
    //! A P-T flash with a split from an earlier flash (0 < L < 1) starts
    //! from its own ratios; with this, from the table too.
    bool warmStartFromTable = false;
    //! In-situ adaptive tabulation (Pope 1997) of two-phase answers: the
    //! largest error of L, x and y of a prediction that grows a record's
    //! trust region; zero: off.
    double isatTolerance = 0.0;
    //! ISAT: the initial half-widths of a record's trust region, as a
    //! fraction of the index cell (0.02 in ln p, 1 K, 0.02 in z); zero:
    //! a record answers only where its prediction was checked.
    double isatInitial = 0.1;
    //! ISAT: records per thread before the table is emptied.
    int isatRecords = 1 << 17;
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
        if (const std::string t = read("OPM_FLASH_BYPASS_TOL"); !t.empty()) {
            settings.bypassTolerance = std::atof(t.c_str());
        }
        if (const std::string w = read("OPM_FLASH_BYPASS_TWIN"); !w.empty()) {
            settings.bypassTemperatureWindow = std::atof(w.c_str());
        }
        const std::string table = read("OPM_FLASH_OBL");
        if (table == "exact") {
            settings.table = PTFlashTableMode::Exact;
        }
        else if (table == "skip") {
            settings.table = PTFlashTableMode::Skip;
        }
        else if (table == "approx") {
            settings.table = PTFlashTableMode::Approximate;
        }
        if (const std::string n = read("OPM_FLASH_OBL_N"); !n.empty()) {
            settings.intervals = std::max(1, std::atoi(n.c_str()));
        }
        const std::string interpolation = read("OPM_FLASH_OBL_INTERP");
        if (interpolation == "simplex") {
            settings.interpolation = Interpolation::Simplex;
        }
        else if (interpolation == "multilinear") {
            settings.interpolation = Interpolation::Multilinear;
        }
        if (const std::string acceptance = read("OPM_FLASH_OBL_ACCEPT"); !acceptance.empty()) {
            settings.acceptance = std::atof(acceptance.c_str());
        }
        if (const std::string negative = read("OPM_FLASH_OBL_NEGATIVE"); !negative.empty()) {
            settings.negativeFlash = negative == "1";
        }
        if (const std::string margin = read("OPM_FLASH_OBL_MARGIN"); !margin.empty()) {
            settings.margin = std::atof(margin.c_str());
        }
        settings.warmStartFromTable = read("OPM_FLASH_OBL_WARM") == "1";
        if (const std::string isat = read("OPM_FLASH_ISAT"); !isat.empty()) {
            settings.isatTolerance = std::atof(isat.c_str());
        }
        if (const std::string initial = read("OPM_FLASH_ISAT_R0"); !initial.empty()) {
            settings.isatInitial = std::atof(initial.c_str());
        }
        settings.printStatistics = read("OPM_FLASH_APPROX_STATS") == "1";
        return settings;
    }
};

} // namespace Opm

#endif // OPM_PTFLASH_APPROXIMATIONS_HPP
