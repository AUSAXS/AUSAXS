// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#pragma once

#include <rigidbody/constraints/DistanceConstraint.h>
#include <rigidbody/detail/BodySymmetrySelector.h>

namespace ausaxs::rigidbody::constraints {
    /**
     * @brief Distance constraint between two given atoms of different bodies, or of their symmetry copies.
     */
    class DistanceConstraintAtom : public DistanceConstraint {
        public:
            /**
             * @param rigidbody The system this constraint belongs to.
             * @param body1 The first body, or one of its symmetry copies.
             * @param iatom1 Index of the first atom in body1.
             * @param body2 The second body, or one of its symmetry copies.
             * @param iatom2 Index of the second atom in body2.
             */
            DistanceConstraintAtom(
                observer_ptr<const Rigidbody> rigidbody, detail::BodySymmetrySelector body1, int iatom1, detail::BodySymmetrySelector body2, int iatom2
            );
            ~DistanceConstraintAtom() override = default;
    };
}
