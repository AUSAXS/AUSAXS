// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#pragma once

#include <data/DataFwd.h>
#include <math/Vector3.h>
#include <utility/observer_ptr.h>

#include <array>
#include <vector>

namespace ausaxs::solvent {
    /**
     * @brief The average solvent density around a molecule relative to the bulk, on a cubic lattice.
     *
     * The density is that of molecular dynamics simulations, learned from the positions of their waters relative to all nearby heavy atoms and
     * the directions of their bonds, see SolventTables.h. It vanishes inside the molecule and has the structure of the hydration shell outside 
     * of it, so a single field describes both the excluded volume and the hydration.
     *
     * The density changes over much shorter distances than the lattice spacing, so each site holds the average over its surroundings. This 
     * makes the result independent of where the lattice is placed, but also reduces the scattering amplitude, see smoothing.
     */
    struct SolventDensity {
        /**
         * @brief Evaluate the density around every atom of @a molecule. Its waters and symmetries are ignored.
         * @param spacing The lattice spacing in Å.
         */
        static SolventDensity create(observer_ptr<const data::Molecule> molecule, double spacing);

        /**
         * @brief The factor by which averaging the density over the surroundings of each site reduces its scattering amplitude.
         */
        static double smoothing(double q, double spacing);

        /**
         * @brief The position of the lattice site with index @a i in excess.
         */
        Vector3<double> position(int i) const;

        /**
         * @brief The volume of bulk solvent holding as much water as the molecule displaces, less what the hydration shell gains, in Å^3.
         */
        double displaced_volume() const;

        Vector3<double> origin;         // the position of the first site
        std::array<int, 3> extent = {}; // the number of sites along each axis
        double spacing = 0;             // the distance between neighbouring sites in Å
        double surface = 0;             // the surface area, as the number of bulk waters that would fit in the layer 3-4 Å from the nearest atom
        std::vector<double> excess;     // the number of water molecules beyond those of the bulk at each site, with z varying the fastest
    };
}
