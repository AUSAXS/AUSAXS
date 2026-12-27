// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#pragma once

#include <hist/detail/CompactCoordinates.h>
#include <solvent/BulkWater.h>
#include <solvent/SolventDensity.h>

#include <vector>

namespace ausaxs::solvent {
    /**
     * @brief The scattering of the solvent with itself, relative to that of the undisturbed bulk solvent.
     *
     *      I(q) = f^2 sum_ij w_i w_j sinc(q r_ij) - N [f_self + f^2 (S(q)-1)] + f^2 A b(q)
     *
     * where w_i is the number of waters beyond those of the bulk at the lattice site i, f the form factor of water, f_self that of a water with
     * itself, and S the structure factor of water.
     *
     * The first term is the scattering of the average density. The second is that of the N = -sum_i w_i displaced waters, whose fluctuations
     * are missing. The last one is proportional to the surface area A. It holds what the surface does to the fluctuations of the water around it, 
     * and the structure of the hydration shell which is specific to each site and hence absent from the average density. Its magnitude b(q) 
     * is calibrated on simulations up to q = 1 Å^-1. It is not known beyond, where it is faded out.
     */
    class SolventScattering {
        public:
            SolventScattering() = default;
            explicit SolventScattering(const SolventDensity& density);

            /**
             * @brief Evaluate the intensity at @a q.
             * @param water The form factor of water at @a q.
             */
            double intensity(double q, const bulk_water::FormFactor& water) const;

        private:
            std::vector<double> pairs;              // the site pairs by distance
            double spacing = 0;                     // the lattice spacing in Å
            double displaced = 0;                   // the number of displaced waters, less those gained by the hydration shell
            double surface = 0;                     // see SolventDensity

            /**
             * @brief The scattering of the average density, sum_ij w_i w_j sinc(q r_ij), corrected for its smoothing.
             */
            double average_density_scattering(double q) const;
    };

    /**
     * @brief The scattering of the atoms with the solvent around them, relative to that of the undisturbed bulk solvent.
     *
     * Every atom is spread over the lattice sites around it, so that all pairs of atoms and sites follow from a single correlation of two fields. 
     * An atom with the form factor f(q) is spread with the density whose transform is f(q) exp(-q^2 sigma^2/2). The Gaussian makes it smooth 
     * enough for the lattice to represent, and is divided out again.
     */
    class AtomSolventScattering {
        public:
            AtomSolventScattering() = default;

            /**
             * @param atoms The atoms by active form factor type. Their weights are ignored.
             */
            AtomSolventScattering(const std::vector<hist::detail::CompactCoordinates>& atoms, const SolventDensity& density);

            /**
             * @brief Evaluate sum_ij f_i(q) w_j sinc(q r_ij), where i runs over the atoms and j over the solvent.
             */
            double amplitude(double q) const;

        private:
            std::vector<double> pairs;  // the atom-site pairs by distance, weighted by the form factor of the atom
            double spacing = 0;         // the lattice spacing in Å
    };
}
