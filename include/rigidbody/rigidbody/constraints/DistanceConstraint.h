// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#pragma once

#include <rigidbody/RigidbodyFwd.h>
#include <rigidbody/constraints/Anchor.h>
#include <rigidbody/constraints/Constraint.h>
#include <utility/observer_ptr.h>

#include <functional>

namespace ausaxs::rigidbody::constraints {
    /**
     * @brief A penalty on the distance between two anchors. Each kind of distance constraint is a thin wrapper choosing the anchors, the target and the penalty.
     */
    class DistanceConstraint : public Constraint {
        public:
            // Maps the current and the target distance to the penalty.
            using Penalty = std::function<double(double distance, double target)>;

            /**
             * @brief Constrain the distance between two anchors. The target is their current distance.
             */
            DistanceConstraint(observer_ptr<const Rigidbody> rigidbody, Anchor anchor1, Anchor anchor2, Penalty penalty);

            /**
             * @brief Constrain the distance between two anchors to the given target.
             */
            DistanceConstraint(observer_ptr<const Rigidbody> rigidbody, Anchor anchor1, Anchor anchor2, double target_distance, Penalty penalty);
            ~DistanceConstraint() override = default;

            /**
             * @brief Evaluate this constraint for the current positions.
             *
             * @return The chi2 contribution of this constraint.
             */
            double evaluate() const override;

            /**
             * @brief The current distance between the two anchors.
             */
            [[nodiscard]] double distance() const;

            [[nodiscard]] const Anchor& get_anchor1() const;
            [[nodiscard]] const Anchor& get_anchor2() const;
            [[nodiscard]] double get_target_distance() const;

        private:
            observer_ptr<const Rigidbody> rigidbody;
            Anchor anchor1;
            Anchor anchor2;
            double d_target;
            Penalty penalty;
    };
}
