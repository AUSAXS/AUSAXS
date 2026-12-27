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

    struct FormFactor {
        double amplitude; // averaged over all orientations of the molecule
        double self;      // the average squared amplitude, i.e. the scattering of a lone molecule
    };

    /**
     * @brief The form factor of a water molecule in the liquid, for the active radiation.
     *
     * The oxygen of a water draws electrons from the hydrogens, which isolated atoms do not account for. For x-rays the modified atomic form 
     * factors of the reference simulations are therefore used, f(q)[1 + a exp(-q^2/2d^2)] with a = 0.12 (O) and -0.48 (H), and d = 2.2 Å^-1
     * (Sorenson et al., J. Chem. Phys. 113, 9149 (2000)).
     */
    FormFactor form_factor(double q);
}
