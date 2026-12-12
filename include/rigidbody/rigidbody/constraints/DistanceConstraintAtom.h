// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#pragma once

#include <rigidbody/constraints/DistanceConstraint.h>

#include <utility>

namespace ausaxs::rigidbody::constraints {
    /**
     * @brief Distance constraint between two given carbon atoms of different bodies, or of their symmetry copies.
     */
    class DistanceConstraintAtom : public DistanceConstraint {
        public:
            /**
             * @param rigidbody The system this constraint belongs to.
             * @param ibody1 Index of the first body.
             * @param iatom1 Index of the first atom in body1.
             * @param ibody2 Index of the second body.
             * @param iatom2 Index of the second atom in body2.
             * @param isym1 Symmetry and replica index for body1 (default: the body itself).
             * @param isym2 Symmetry and replica index for body2 (default: the body itself).
             */
            DistanceConstraintAtom(
                observer_ptr<const Rigidbody> rigidbody,
                int ibody1, int iatom1, int ibody2, int iatom2,
                std::pair<int, int> isym1 = {-1, -1}, std::pair<int, int> isym2 = {-1, -1}
            );
            ~DistanceConstraintAtom() override = default;
    };
}
