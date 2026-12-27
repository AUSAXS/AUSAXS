// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#pragma once

// the lattice transform is only available when built with pocketfft; see the POCKETFFT option
#if defined(POCKETFFT_AVAILABLE)

#include <grid/detail/GridExcludedVolume.h>
#include <hist/distribution/WeightedDistribution1D.h>
#include <math/Vector3.h>

#include <array>
#include <vector>

/**
 * @brief Pair-distance histograms of point sets supported on an orthogonal lattice.
 */
namespace ausaxs::hist::detail::lattice {
    /**
     * @brief The self- and cross-correlations of a two-component lattice point set.
     */
    struct Correlations {
        WeightedDistribution1D first;   // first-first pairs
        WeightedDistribution1D second;  // second-second pairs
        WeightedDistribution1D cross;   // first-second pairs, counted once in each direction
    };

    /**
     * @brief The self-correlation histogram of lattice sites with independent axis spacings.
     *
     * Sites must be unique and non-negative. Zero-displacement self-pairs are excluded.
     * @param sites Integer lattice coordinates.
     * @param spacing Positive lattice spacings along x, y and z, in Å.
     * @param inv_bin_width The inverse histogram bin width.
     * @param bin_count The size of the returned histogram.
     */
    WeightedDistribution1D self_correlation(
        const std::vector<Vector3<int>>& sites, const std::array<double, 3>& spacing, double inv_bin_width, int bin_count
    );

    /**
     * @brief The three correlation histograms of the interior and surface excluded volume points.
     *
     * @param exv The excluded volume. Its interior and surface sites and the lattice spacing are used.
     * @param inv_bin_width The inverse histogram bin width, as used by the distance calculators.
     * @param bin_count The size of the returned histograms.
     */
    Correlations correlations(const grid::exv::GridExcludedVolume& exv, double inv_bin_width, int bin_count);

    /**
     * @brief The self-correlation sum_r f(r) f(r+d) of a real-valued field, summed over all displacements d of the same length.
     *
     * @param field The value of the field at each lattice site, with the last axis varying the fastest.
     * @param extent The number of sites along each axis.
     * @return The correlation by |d|^2 in units of the lattice spacing. This includes the zero displacement.
     */
    std::vector<double> self_correlation(const std::vector<double>& field, const std::array<int, 3>& extent);

    /**
     * @brief The cross-correlation sum_r f(r) g(r+d) of two real-valued fields, summed as above.
     *
     * @param f_extent The number of sites of @a f along each axis.
     * @param f_origin The site of @a g where the first site of @a f is located. It may lie outside of @a g.
     * @param g_extent The number of sites of @a g along each axis.
     */
    std::vector<double> cross_correlation(
        const std::vector<double>& f, const std::array<int, 3>& f_extent, const std::array<int, 3>& f_origin, 
        const std::vector<double>& g, const std::array<int, 3>& g_extent
    );
}

#endif
