// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#pragma once

#include <api/api_helper.h>

/**
 * @brief Get the value of a setting as a string, and its type.
 *        Besides the names of the settings files, "neutron_d2o_fraction" reads the neutron solvent density as the
 *        D2O fraction of an H2O/D2O mixture; it lies outside [0, 1] if no such mixture exists.
 */
extern "C" API int get_setting(
    const char* name,
    const char** value,
    const char** type,
    int* status
);

/**
 * @brief Set a setting from a string.
 *        Besides the names of the settings files, "neutron_d2o_fraction" sets the neutron solvent density to that of
 *        an H2O/D2O mixture with the given D2O fraction, between 0 and 1.
 */
extern "C" API void set_setting(
    const char* name,
    const char* value,
    int* status
);

extern "C" API void save_settings(
    const char* path,
    int* status
);

extern "C" API void load_settings(
    const char* path,
    int* status
);

/**
 * @brief Restore every setting to its default value.
 */
extern "C" API void reset_settings(
    int* status
);

/**
 * @brief The default q-axis of the Debye transforms, i.e. the one used when no q values are given.
 */
extern "C" API int get_q_axis(
    const double** q,
    int* n_points,
    int* status
);
