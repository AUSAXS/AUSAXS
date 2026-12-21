// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#pragma once

namespace ausaxs::rigidbody::detail {
    /**
     * @brief Selects a body, or one of its symmetry copies.
     */
    struct BodySymmetrySelector {
        int body;
        int symmetry = -1;  // -1: the body itself; otherwise the symmetry generating the copy
        int replica = 0;    // which copy of that symmetry
    };
}
