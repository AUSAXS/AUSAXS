// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#pragma once

#include <io/ExistingFile.h>
#include <io/Folder.h>

#include <string>
#include <vector>

namespace ausaxs::settings {
    namespace detail {
        void parse_option(const std::string& name, const std::vector<std::string>& value);
        bool is_comment_char(char c);
    }

    /**
     * @brief Read the settings from a file.
     * @param tool The tool reading the file. A file written for another tool is refused with an exception, since its values
     *             include that tool's defaults. A file without an owner, such as a hand-written one, applies to every tool.
     *             If empty, the owner is not checked.
     */
    void read(const ausaxs::io::ExistingFile& path, const std::string& tool = "");

    /**
     * @brief Write the settings to a file.
     * @param tool The tool the file is written for, which is recorded as its owner. If empty, the file has no owner.
     */
    void write(const ausaxs::io::File& path, const std::string& tool = "");

    /**
     * @brief The name of the settings file of a tool: config.<tool>.conf.
     */
    std::string file_name(const std::string& tool);

    /**
     * @brief Look for a settings file of a tool in the given directory, and read it if found.
     *        The tool's own file (see file_name) is preferred. Otherwise the generic names settings.txt, setting.txt, setup.txt
     *        and config.txt are tried, skipping any file owned by another tool.
     * @return True if a settings file was found and read.
     */
    bool discover(const ausaxs::io::Folder& path, const std::string& tool);

    /**
     * @brief Restore every registered setting, and the internal_state flags, to their default values.
     */
    void reset();
}