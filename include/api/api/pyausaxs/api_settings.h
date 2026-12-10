// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#pragma once

#include <api/api_helper.h>

extern "C" API int get_setting(
    const char* name,
    const char** value,
    const char** type,
    int* status
);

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

/**
 * @brief Set the neutron solvent density to that of an H2O/D2O mixture with the given D2O fraction, between 0 and 1.
 */
extern "C" API void set_neutron_d2o_fraction(
    double d2o_fraction,
    int* status
);

/**
 * @brief The D2O fraction of the H2O/D2O mixture with the current neutron solvent density.
 *        It lies outside [0, 1] if no such mixture exists.
 */
extern "C" API void get_neutron_d2o_fraction(
    double* d2o_fraction,
    int* status
);
