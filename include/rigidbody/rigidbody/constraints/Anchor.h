// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#pragma once

#include <math/Vector3.h>
#include <rigidbody/RigidbodyFwd.h>

namespace ausaxs::rigidbody::constraints {
    /**
     * @brief A point fixed in a body, or in one symmetry copy of that body. It follows the body through every transform.
     *
     * The point is given in the frame of the body's initial conformation, which has the centre of mass at its origin. It need not coincide with an atom.
     */
    struct Anchor {
        int ibody;                          // the body carrying the point
        Vector3<double> local = {0, 0, 0};  // the point in the frame of the body's initial conformation
        int isymmetry = -1;                 // -1: the body itself; otherwise the symmetry generating the copy carrying the point
        int ireplica = 0;                   // which copy of that symmetry

        /**
         * @brief The current position of the point.
         */
        [[nodiscard]] Vector3<double> position(const Rigidbody& rigidbody) const;

        /**
         * @brief Anchor at the position of an atom.
         */
        [[nodiscard]] static Anchor at_atom(const Rigidbody& rigidbody, int ibody, int iatom, int isymmetry = -1, int ireplica = 0);

        /**
         * @brief Anchor at the centre of mass of a body.
         */
        [[nodiscard]] static Anchor at_centre(int ibody, int isymmetry = -1, int ireplica = 0);
    };
}
