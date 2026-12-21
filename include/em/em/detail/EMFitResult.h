// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#pragma once

#include <fitter/FitResult.h>

namespace ausaxs::fitter {
    class EMFitResult : public FitResult {
        public:
            using FitResult::FitResult;
            ~EMFitResult() override = default;

            [[nodiscard]] std::string to_string() const noexcept override;

            double level = 0; // The optimal cutoff as a PyMOL level, in units of the map's root-mean-square.
            double mass = 0;  // The approximate mass of the dummy structure at the optimal cutoff, in kDa.

            /**
             * @brief The χ² landscapes of the cutoff scan. 
             *        Each has the three columns [level | χ²/dof | mass in kDa], sorted by level.
             */
            struct EMFitInfo {
                Dataset evaluated;      // Every cutoff evaluated while scanning the levels.
                Dataset smoothed;       // The moving average of the scan, near its minimum.
                Dataset minima;         // The local minima of the smoothed scan near its absolute minimum.
                Dataset near_minimum;   // The cutoffs sampled around the minimum to average out the hydration noise. Empty without hydration.
                Dataset water_factors;  // [iteration | fitted water scaling factor]. Empty without hydration.
            } em_info;
    };
}
