// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#pragma once

#include <rigidbody/constraints/DistanceConstraint.h>

#include <utility>

namespace ausaxs::rigidbody::constraints {
    /**
     * @brief Pushes the centres of two bodies, represented as in DistanceConstraintCM, at least a target distance apart.
     */
    class RepellerConstraint : public DistanceConstraint {
        public: 
            /**
             * Complexity: O(n)
             */
            RepellerConstraint(
                observer_ptr<const Rigidbody> rigidbody, double target_distance, 
                int ibody1, int ibody2, std::pair<int, int> isym1 = {-1, -1}, std::pair<int, int> isym2 = {-1, -1}
            );
            ~RepellerConstraint() override = default;
    };
}
