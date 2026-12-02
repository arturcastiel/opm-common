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
    //! Exact: all-two-phase and boundary cells start the split, kept only
    //! where it proves the feed unstable; elsewhere the stability test
    //! starts its trials where they ended at the vertices
    Seed,
    //! Seed, and a cell whose vertices are all single-phase with one label
    //! and clear of instability by the margins answers single-phase
    Margin,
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
 * | OPM_FLASH_OBL | off, exact, skip, approx, seed, margin | off | the table of PTFlashTable, see PTFlashTableMode |
 * | OPM_FLASH_OBL_N | intervals per axis | 32 | the table's resolution |
 * | OPM_FLASH_OBL_NEGATIVE | 0, 1 | 1 | boundary cells from negative-flash vertices |
 * | OPM_FLASH_OBL_MARGIN | ln K error | 0.05 | margin of a single-phase verdict in a boundary cell |
 * | OPM_FLASH_OBL_WARM | 0, 1 | 0 | a split from an earlier flash also starts from the table |
 * | OPM_FLASH_OBL_ACCEPT | tolerance | 0 | approx: largest |ln(f_L/f_V)| of an interpolated split |
 * | OPM_FLASH_OBL_INTERP | multilinear, simplex | by size | interpolation; simplex from four components |
 * | OPM_FLASH_OBL_GIVEUP | queries | 64 | a box none of whose first queries the table answered is not asked again; 0: never |
 * | OPM_FLASH_OBL_TPD | tangent-plane distance | 0.01 | margin: smallest distance of a vertex's trial stationary point |
 * | OPM_FLASH_OBL_SPREAD | factor | 1 | margin: that distance at least this times its spread over the box |
 * | OPM_FLASH_OBL_CRITICAL | critical distance | 0.1 | margin: smallest critical distance where the trials collapsed |
 * | OPM_FLASH_OBL_SHARED | 0, 1 | 1 | one table for all threads; 0: one per thread |
 * | OPM_FLASH_OBL_START_ALL | 0, 1 | 1 | seed: start a trial only where it reached a stationary point at every vertex |
 * | OPM_FLASH_OBL_SHADOW | epsilon | 0 | margin by the shadow-region rule instead, see shadowEpsilon; 0: off |
 * | OPM_FLASH_OBL_START_NEWTON | evaluation | 1 | seed: second-order steps of a started trial from this evaluation on |
 * | OPM_FLASH_APPROX_STATS | 0, 1 | 0 | what the table did, on stderr at exit |
 *
 * The table is kept for the life of the process and shared by its threads
 * (one per thread with OPM_FLASH_OBL_SHARED=0), so a simulator fills it once
 * per run.
 */
struct PTFlashApproximations
{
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
    //! A box none of whose first giveUpQueries queries the table answered
    //! without the flash is not asked again; zero: every box is asked.
    int giveUpQueries = 64;
    //! Margin mode: a vertex whose trial phase ended at a stationary point
    //! away from the feed is clear of instability when the tangent-plane
    //! distance there, -ln S, is at least tpdMargin and at least
    //! spreadFactor times the spread of that distance over the vertices of
    //! the box, so that it stays positive inside the box where it varies
    //! up to about linearly.
    double tpdMargin = 0.01;
    double spreadFactor = 1.0;
    //! Margin mode: where a trial collapsed onto the feed at every vertex,
    //! Michelsen's critical distance of every vertex is at least this (one
    //! for an ideal mixture, zero at a critical point or on the spinodal).
    double criticalMargin = 0.1;
    //! One table shared by the threads of the process; otherwise one per
    //! thread.
    bool shared = true;
    //! Seed and Margin: a trial starts from the table only where it reached
    //! a stationary point at every vertex of the box (where it did at some
    //! only, the point may vanish inside the box, and a start there falls
    //! onto the feed); otherwise wherever it did at one.
    bool startOnlyWhereAll = true;
    //! Seed and Margin: the evaluation of a started trial from which on it
    //! takes second-order steps.
    int startNewton = 1;
    //! Margin mode by the shadow-region rule (Rasmussen et al. 2006, as
    //! US 7,548,840 states it) instead of the margins above, where positive:
    //! a state is answered single-phase only in a box whose trials collapsed
    //! at every vertex, and only where its relative change from one of them
    //! in p, T and every z_i is below shadowEpsilon times that vertex's
    //! critical distance (the smallest eigenvalue of B); boxes with a
    //! stationary point at a vertex start the test from it.
    double shadowEpsilon = 0.0;
    //! Report what the table did on stderr.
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
        else if (table == "seed") {
            settings.table = PTFlashTableMode::Seed;
        }
        else if (table == "margin") {
            settings.table = PTFlashTableMode::Margin;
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
        if (const std::string giveUp = read("OPM_FLASH_OBL_GIVEUP"); !giveUp.empty()) {
            settings.giveUpQueries = std::max(0, std::atoi(giveUp.c_str()));
        }
        if (const std::string tpd = read("OPM_FLASH_OBL_TPD"); !tpd.empty()) {
            settings.tpdMargin = std::atof(tpd.c_str());
        }
        if (const std::string spread = read("OPM_FLASH_OBL_SPREAD"); !spread.empty()) {
            settings.spreadFactor = std::atof(spread.c_str());
        }
        if (const std::string critical = read("OPM_FLASH_OBL_CRITICAL"); !critical.empty()) {
            settings.criticalMargin = std::atof(critical.c_str());
        }
        if (const std::string shared = read("OPM_FLASH_OBL_SHARED"); !shared.empty()) {
            settings.shared = shared != "0";
        }
        if (const std::string all = read("OPM_FLASH_OBL_START_ALL"); !all.empty()) {
            settings.startOnlyWhereAll = all != "0";
        }
        if (const std::string shadow = read("OPM_FLASH_OBL_SHADOW"); !shadow.empty()) {
            settings.shadowEpsilon = std::atof(shadow.c_str());
        }
        if (const std::string newton = read("OPM_FLASH_OBL_START_NEWTON"); !newton.empty()) {
            settings.startNewton = std::max(1, std::atoi(newton.c_str()));
        }
        settings.printStatistics = read("OPM_FLASH_APPROX_STATS") == "1";
        return settings;
    }
};

} // namespace Opm

#endif // OPM_PTFLASH_APPROXIMATIONS_HPP
