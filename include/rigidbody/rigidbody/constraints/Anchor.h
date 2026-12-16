// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#pragma once

#include <math/Vector3.h>
#include <rigidbody/RigidbodyFwd.h>
#include <rigidbody/detail/BodySymmetrySelector.h>

namespace ausaxs::rigidbody::constraints {
    /**
     * @brief A point fixed in a body, or in one symmetry copy of that body. It follows the body through every transform.
     *
     * The point is given in the frame of the body's initial conformation, which has the centre of mass at its origin. It need not coincide with an atom.
     */
    struct Anchor {
        detail::BodySymmetrySelector body;  // the body, or symmetry copy, carrying the point
        Vector3<double> local = {0, 0, 0};  // the point in the frame of the body's initial conformation

        /**
         * @brief The current position of the point.
         */
        [[nodiscard]] Vector3<double> position(const Rigidbody& rigidbody) const;

        /**
         * @brief Anchor at the position of an atom.
         */
        [[nodiscard]] static Anchor at_atom(const Rigidbody& rigidbody, detail::BodySymmetrySelector body, int iatom);

        /**
         * @brief Anchor at the centre of mass of a body.
         */
        [[nodiscard]] static Anchor at_centre(detail::BodySymmetrySelector body);
    };
}
