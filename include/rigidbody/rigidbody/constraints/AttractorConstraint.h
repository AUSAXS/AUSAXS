// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#pragma once

#include <rigidbody/constraints/DistanceConstraint.h>

#include <utility>

namespace ausaxs::rigidbody::constraints {
    /**
     * @brief Pulls the centres of two bodies, represented as in DistanceConstraintCM, to within a target distance.
     */
    class AttractorConstraint : public DistanceConstraint {
        public: 
            /**
             * Complexity: O(n)
             */
            AttractorConstraint(
                observer_ptr<const Rigidbody> rigidbody, double target_distance, 
                int ibody1, int ibody2, std::pair<int, int> isym1 = {-1, -1}, std::pair<int, int> isym2 = {-1, -1}
            );
            ~AttractorConstraint() override = default;
    };
}
