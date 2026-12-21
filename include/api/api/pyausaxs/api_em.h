// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#pragma once

#include <api/api_helper.h>

/**
 * Levels are PyMOL levels: cutoffs in units of the root-mean-square of the map. 
 */

extern "C" API int em_map_read(
    const char* filename,
    int* status
);

/**
 * The approximate mass in kDa of the dummy structure of the map at the given level.
 */
extern "C" API void em_map_mass(
    int map_id, double level,
    double* mass,
    int* status
);

/**
 * Save the dummy structure of the map at the given level as a PDB file. It is hydrated if the "hydrate" setting is on. 
 */
extern "C" API void em_map_save_model(
    int map_id, double level, const char* path,
    int* status
);

/**
 * Fit the map to a dataset by scanning the levels from level_min to level_max for the best cutoff. 
 * The result is read with the fit_get_* functions, and its EM part with the em_fit_get_* functions.
 */
extern "C" API int em_map_fit(
    int map_id, int data_id, double level_min, double level_max,
    int* status
);

/**
 * The optimal level of an EM fit, and the approximate mass in kDa of the dummy structure there.
 */
extern "C" API void em_fit_get_info(
    int fit_id,
    double* level, double* mass,
    int* status
);

/**
 * The χ² landscapes of an EM fit, each sorted by level, with the reduced χ² and the mass in kDa at each level.
 */

/**
 * Every level evaluated while scanning.
 */
extern "C" API int em_fit_get_landscape(
    int fit_id,
    double** level, double** chi2r, double** mass, int* n_points,
    int* status
);

/**
 * The moving average of the scan near its minimum.
 */
extern "C" API int em_fit_get_smoothed_landscape(
    int fit_id,
    double** level, double** chi2r, double** mass, int* n_points,
    int* status
);

/**
 * The local minima of the smoothed scan.
 */
extern "C" API int em_fit_get_minima(
    int fit_id,
    double** level, double** chi2r, double** mass, int* n_points,
    int* status
);

/**
 * The levels sampled around the minimum, which is empty without hydration.
 */
extern "C" API int em_fit_get_near_minimum(
    int fit_id,
    double** level, double** chi2r, double** mass, int* n_points,
    int* status
);
