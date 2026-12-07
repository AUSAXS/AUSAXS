// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#pragma once

#include <io/IOFwd.h>

#include <string>

namespace ausaxs::net {
    /**
     * @brief A function that downloads @a url to the file @a path, and returns whether it succeeded.
     *
     * It must not throw. A false return, or a true one without a file at @a path, counts as a failure.
     */
    using download_handler = bool (*)(const char* url, const char* path);

    /**
     * @brief Download the given URL as a file.
     *
     * The download goes through the handler set with set_download_handler if there is one, and otherwise through libcurl. The WebAssembly
     * build has no libcurl, so there the download fails unless a handler is set; pyAUSAXS sets one in the browser. Nothing is downloaded in
     * offline mode. The file is written under a temporary name and only moved into place once complete, so a failed or interrupted download
     * never leaves a partial file at @a path.
     *
     * @param url The full URL, with its scheme.
     * @param show_progress Print the progress of the download as it runs. Meant for large files. Only libcurl reports it.
     * @return True if the download was successful, false otherwise.
     */
    bool download(const std::string& url, const io::File& path, bool show_progress = false);

    /**
     * @brief Download through @a handler from now on, in place of libcurl. nullptr restores the default.
     */
    void set_download_handler(download_handler handler) noexcept;
}
