// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#pragma once

#include <constants/Constants.h>

namespace ausaxs::solvent::bulk_water {
    constexpr double number_density = constants::charge::density::water/10; // molecules per Å^3; each has ten electrons

    /**
     * @brief The oxygen-oxygen structure factor S(q) of bulk water.
     */
    double structure_factor(double q);
}
