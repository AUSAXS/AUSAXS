// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#pragma once

#include <rigidbody/constraints/DistanceConstraint.h>

#include <utility>

namespace ausaxs::rigidbody::constraints {
    /**
     * @brief Pushes the centres of mass of two bodies at least a target distance apart.
     */
    class RepellerConstraint : public DistanceConstraint {
        public: 
            RepellerConstraint(
                observer_ptr<const Rigidbody> rigidbody, double target_distance, 
                int ibody1, int ibody2, std::pair<int, int> isym1 = {-1, -1}, std::pair<int, int> isym2 = {-1, -1}
            );
            ~RepellerConstraint() override = default;
    };
}
