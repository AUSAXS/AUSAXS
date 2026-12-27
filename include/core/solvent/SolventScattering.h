// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#pragma once

#include <hist/distribution/detail/WeightedEntry.h>
#include <solvent/SolventDensity.h>

#include <span>
#include <vector>

namespace ausaxs::solvent {
    /**
     * @brief The derivative of sinc(qd) with respect to the distance d.
     */
    double sinc_derivative(double q, double d);

    /**
     * @brief The Debye sum over a histogram whose bin i is centred on i*bin_width, accounting for where the pairs lie within each bin.
     *
     * The solvent density relative to bulk has both signs, so the mean distance of a bin is not meaningful, and is dominated by round-off when 
     * the pairs nearly cancel. The kernel is therefore expanded around the centre of the bin to first order instead.
     */
    double debye_sum(std::span<const hist::detail::WeightedEntry> pairs, double bin_width, double q);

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
            static constexpr double bin_width = 0.05;
            std::vector<hist::detail::WeightedEntry> pairs; // the site pairs by distance
            std::vector<double> correlated_pairs;           // the pairs within reach of h by distance, weighted by h
            double spacing = 0;                             // the lattice spacing in Å
            double excess = 0;                              // the number of waters beyond those of the bulk; negative for a displaced volume

            /**
             * @brief The scattering of the average density, sum_ij w_i w_j sinc(q r_ij), corrected for its smoothing.
             */
            double average_density_scattering(double q) const;
    };
}
