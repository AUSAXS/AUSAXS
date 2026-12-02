// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#pragma once

#include <io/ExistingFile.h>

#include <string>
#include <vector>

namespace ausaxs::settings {
    namespace detail {
        void parse_option(const std::string& name, const std::vector<std::string>& value);
        bool is_comment_char(char c);
    }

    /**
     * @brief Read the settings from a file.
     */
    void read(const ausaxs::io::ExistingFile& path);

    /**
     * @brief Write the settings to a file.
     */
    void write(const ausaxs::io::File& path);

    /**
     * @brief Restore every registered setting, and the internal_state flags, to their default values.
     */
    void reset();
}