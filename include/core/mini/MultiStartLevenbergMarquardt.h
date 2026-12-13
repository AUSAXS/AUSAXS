// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#pragma once

#include <mini/Minimizer.h>

#include <vector>

namespace ausaxs::mini {
    /**
     * @brief A global least-squares minimizer for a few bounded parameters: Levenberg-Marquardt started from the minima of a coarse grid.
     *
     * The residual function is evaluated on a regular grid spanning the bounds, including them. Levenberg-Marquardt is then
     * started from the guess, if one is given, and from every grid point which is a local minimum of the grid (lowest first, at
     * most max_starts of them), keeping the best result. The grid must be fine enough to put a point in the basin of the global
     * minimum; a basin narrower than the grid spacing can be missed.
     *
     * The grid has 21 points for one parameter, 11 per parameter for two, 7 for three, 5 for four, and 4 beyond, so it costs 21
     * evaluations for one parameter and 1024 for five; each local run costs tens.
     *
     * A parameter without bounds cannot be gridded; with any such parameter this is a single Levenberg-Marquardt run from the guess.
     */
    class MultiStartLevenbergMarquardt : public Minimizer {
        public:
            MultiStartLevenbergMarquardt() = default;
            MultiStartLevenbergMarquardt(residual_function func, const std::vector<Parameter>& params);
            ~MultiStartLevenbergMarquardt() override = default;

            /**
             * @brief The maximum number of grid minima used as starting points, in addition to the guess.
             */
            int max_starts = 10;

        private:
            Result minimize_override() override;
    };
}
