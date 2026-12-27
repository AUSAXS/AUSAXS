// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#pragma once

#include <rigidbody/selection/ParameterMask.h>

#include <vector>

namespace ausaxs::rigidbody::selection {
    /**
     * @brief Determines which transformation parameters are active each step, by cycling through a list of masks or drawing one at random.
     */
    struct ParameterMaskStrategy {
        ParameterMask next();

        std::vector<ParameterMask> masks = {ParameterMask::all()};
        bool random = false;
        int step = 0; //< the index of the next mask in the cycle
    };
}
