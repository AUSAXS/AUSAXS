// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#pragma once

#include <rigidbody/constraints/DistanceConstraint.h>
#include <rigidbody/detail/BodySymmetrySelector.h>

namespace ausaxs::rigidbody::constraints {
    /**
     * @brief Pulls the centres of mass of two bodies to within a target distance.
     */
    class AttractorConstraint : public DistanceConstraint {
        public: 
            AttractorConstraint(
                observer_ptr<const Rigidbody> rigidbody, double target_distance, detail::BodySymmetrySelector body1, detail::BodySymmetrySelector body2
            );

            /**
             * @brief Attract the bodies until they can touch, i.e. until the spheres enclosing them overlap.
             */
            AttractorConstraint(observer_ptr<const Rigidbody> rigidbody, detail::BodySymmetrySelector body1, detail::BodySymmetrySelector body2);
            ~AttractorConstraint() override = default;
    };
}
