// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#pragma once

#include <api/api_helper.h>

/**
 * @brief The distance histogram of a set of weighted points, summed over the unordered pairs i < j, i.e. without self-correlations.
 *        The bins are equidistant, and end at the last nonzero count. No form factors, excluded volume or implicit hydrogens are used;
 *        the global settings are left as they were.
 *
 * @param x, y, z, w The coordinates and weights of the points.
 * @param n_points The number of points.
 * @param counts Output: the summed weight products of the pairs in each bin.
 * @param axis Output: the distance of each bin.
 * @param n_bins Output: the number of bins.
 * @return The id of the object owning the output arrays, to be deallocated by the caller.
 */
extern "C" API int shape2sas_distance_histogram(
    const double* x, const double* y, const double* z, const double* w, int n_points,
    double** counts, double** axis, int* n_bins,
    int* status
);

/**
 * @brief The Debye transform I(q) = sum_d counts(d)*sinc(q*d) of a given distance histogram, evaluated directly at the given q values.
 *
 * @param axis, counts The distance and count of each bin. The distances may have any spacing.
 * @param n_bins The number of bins.
 * @param q The q values to evaluate.
 * @param I Output: the intensity at each q.
 * @param n_q The number of q values.
 */
extern "C" API void shape2sas_debye_transform(
    const double* axis, const double* counts, int n_bins,
    const double* q, double* I, int n_q,
    int* status
);
