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
 * The result is read with the fit_get_* functions, and its EM part with em_fit_get_info and em_fit_get_landscape.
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
 * A χ² landscape of an EM fit, sorted by level, with the reduced χ² and the mass in kDa at each level. 
 * The name is one of 
 *  "evaluated":    every level evaluated while scanning,
 *  "smoothed":     the moving average of the scan near its minimum,
 *  "minima":       the local minima of the smoothed scan,
 *  "near_minimum": the levels sampled around the minimum, which is empty without hydration.
 */
extern "C" API int em_fit_get_landscape(
    int fit_id, const char* name,
    double** level, double** chi2r, double** mass, int* n_points,
    int* status
);
