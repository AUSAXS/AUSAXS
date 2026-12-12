// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#pragma once

#include <math/Vector3.h>
#include <rigidbody/RigidbodyFwd.h>

namespace ausaxs::rigidbody::constraints {
    /**
     * @brief A point fixed in a body, or in one symmetry copy of that body. Constraint endpoints are anchors.
     */
    struct Anchor {
        int ibody;              // the body carrying the point
        int iatom;              // the atom marking the point
        int isymmetry = -1;     // -1: the body itself; otherwise the symmetry generating the copy carrying the point
        int ireplica = 0;       // which copy of that symmetry

        /**
         * @brief The current position of the point: its place in the body's initial conformation, moved by the body's absolute transform.
         */
        [[nodiscard]] Vector3<double> position(const Rigidbody& rigidbody) const;

        /**
         * @brief Anchor a body, or one of its symmetry copies, at the carbon nearest its centre of mass.
         *        Throws if the body has no carbon.
         */
        [[nodiscard]] static Anchor nearest_centre(const Rigidbody& rigidbody, int ibody, int isymmetry = -1, int ireplica = 0);
    };
}
