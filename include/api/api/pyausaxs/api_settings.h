// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#pragma once

#include <api/api_helper.h>

/**
 * @brief Get the value of a setting as a string, and its type.
 */
extern "C" API int get_setting(
    const char* name,
    const char** value,
    const char** type,
    int* status
);

/**
 * @brief Set a setting from a string.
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
