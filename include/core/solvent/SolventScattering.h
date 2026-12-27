// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#pragma once

#include <hist/detail/CompactCoordinates.h>
#include <solvent/SolventDensity.h>

#include <vector>

namespace ausaxs::solvent {
    /**
     * @brief The scattering of the solvent with itself, relative to that of the undisturbed bulk solvent.
     *
     * Place the molecule in a box of bulk water with the pair correlation function h(r) = g(r)-1, and scale each water by the local density 
     * 1+w(r), where w is the density relative to bulk. The scattering beyond that of the undisturbed box, averaged over all placements, is
     *
     *      I(q) = f^2 sum_ij w_i w_j [1 + h(r_ij)] sinc(q r_ij) + N [f_self + 2 f^2 (S(q)-1)],    N = sum_i w_i
     *
     * where the sums run over the lattice sites, f is the form factor of water, and f_self that of a water with itself. The first term in the 
     * bracket is the scattering of the average density, and the remaining ones are the fluctuations of the water around it. Scaling a water 
     * by 1+w also scales its self-correlation by (1+w)^2, although it represents only 1+w waters; this is corrected for in f_self.
     */
    class SolventScattering {
        public:
            SolventScattering() = default;
            explicit SolventScattering(const SolventDensity& density);

            /**
             * @brief Evaluate the intensity at @a q.
             * @param f The form factor of water at @a q.
             * @param f_self The self-correlation form factor of water at @a q.
             */
            double intensity(double q, double f, double f_self) const;

        private:
            std::vector<double> pairs;              // the site pairs by distance
            std::vector<double> correlated_pairs;   // the pairs within reach of h by distance, weighted by h
            double spacing = 0;                     // the lattice spacing in Å
            double excess = 0;                      // the number of waters beyond those of the bulk; negative for a displaced volume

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
