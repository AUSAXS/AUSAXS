// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#pragma once

// Penalty functions for the distance constraints. Each maps the current distance between the two anchors and the
// target distance to a non-negative penalty added to the optimisation score.
namespace ausaxs::rigidbody::constraints::functions {
    /**
     * @brief Two-sided penalty, quartic in the offset from the target.
     */
    inline double quartic(double distance, double target) {
        double offset = distance - target;
        return offset*offset*offset*offset*10;
    }

    /**
     * @brief Penalty for being further apart than the target, quadratic in the offset.
     */
    inline double attractor(double distance, double target) {
        if (distance < target) {return 0;}
        double offset = distance - target;
        return offset*offset*10;
    }

    /**
     * @brief Penalty for being closer than the target, quadratic in the offset.
     */
    inline double repeller(double distance, double target) {
        if (target < distance) {return 0;}
        double offset = distance - target;
        return offset*offset*10;
    }
}
