// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#pragma once

#include <rigidbody/constraints/DistanceConstraint.h>
#include <rigidbody/detail/BodySymmetrySelector.h>

namespace ausaxs::rigidbody::constraints {
    /**
     * @brief Distance constraint between the centres of mass of two bodies, or of their symmetry copies. The target is the current distance.
     */
    class DistanceConstraintCM : public DistanceConstraint {
        public:
            DistanceConstraintCM(observer_ptr<const Rigidbody> rigidbody, detail::BodySymmetrySelector body1, detail::BodySymmetrySelector body2);
            ~DistanceConstraintCM() override = default;
    };
}
