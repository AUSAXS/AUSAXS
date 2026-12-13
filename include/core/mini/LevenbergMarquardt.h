// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#pragma once

#include <mini/Minimizer.h>

#include <vector>

namespace ausaxs::mini {
    /**
     * @brief A Levenberg-Marquardt least-squares minimizer.
     *
     * The Jacobian of the residuals is approximated by forward differences, so each iteration costs one evaluation per free parameter
     * plus one per trial step. Bounded parameters are handled by projecting each step onto the box, and freezing any parameter which
     * sits on a bound while the gradient points out of it. A fit that converges with a parameter on a bound where chi2 is flat
     * probes inwards from that bound and continues if a probe is lower, since a flat bound is stationary without being a minimum.
     *
     * This is a local method: it finds the minimum of the basin it starts in. See MultiStartLevenbergMarquardt for a global search.
     */
    class LevenbergMarquardt : public Minimizer {
        public:
            LevenbergMarquardt() = default;
            LevenbergMarquardt(residual_function func, const std::vector<Parameter>& params);
            ~LevenbergMarquardt() override = default;

        private:
            Result minimize_override() override;
    };
}
