// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#pragma once

#include <api/api_helper.h>

extern "C" API bool io_is_pdb(
    const char* path,
    int* status
);

extern "C" API bool io_is_saxs_data(
    const char* path,
    int* status
);

extern "C" API bool io_is_em_map(
    const char* path,
    int* status
);

extern "C" API bool io_is_rigidbody_config(
    const char* path,
    int* status
);
/**
 * @brief Download files through @a handler from now on, in place of libcurl. nullptr restores the default.
 *
 * @a handler is called with the full URL and the path to write the file to, and returns whether it succeeded. It must not throw. The
 * WebAssembly build has no libcurl, so it can only download through a handler; pyAUSAXS sets one in the browser.
 */
extern "C" API void set_download_handler(
    bool (*handler)(const char* url, const char* path),
    int* status
);
