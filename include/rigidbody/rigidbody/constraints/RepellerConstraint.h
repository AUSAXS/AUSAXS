// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#pragma once

#include <rigidbody/constraints/DistanceConstraint.h>
#include <rigidbody/detail/BodySymmetrySelector.h>

namespace ausaxs::rigidbody::constraints {
    /**
     * @brief Pushes the centres of mass of two bodies at least a target distance apart.
     */
    class RepellerConstraint : public DistanceConstraint {
        public: 
            RepellerConstraint(
                observer_ptr<const Rigidbody> rigidbody, double target_distance, detail::BodySymmetrySelector body1, detail::BodySymmetrySelector body2
            );
            ~RepellerConstraint() override = default;
    };
}
