// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#pragma once

#include <rigidbody/constraints/DistanceConstraint.h>

#include <utility>

namespace ausaxs::rigidbody::constraints {
    /**
     * @brief Distance constraint between the centres of mass of two bodies, or of their symmetry copies. The target is the current distance.
     */
    class DistanceConstraintCM : public DistanceConstraint {
        public:
            DistanceConstraintCM(observer_ptr<const Rigidbody> rigidbody, int ibody1, int ibody2, std::pair<int, int> isym1 = {-1, -1}, std::pair<int, int> isym2 = {-1, -1});
            ~DistanceConstraintCM() override = default;
    };
}
