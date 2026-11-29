// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#include <settings/SettingsIO.h>

#include <settings/SettingsIORegistry.h>
#include <utility/Console.h>
#include <utility/StringUtils.h>

#include <fstream>
#include <string_view>
#include <unordered_map>
#include <utility>

using namespace ausaxs;

namespace {
    const std::unordered_map<std::string, std::string> deprecated_options = {
        {"bin_count", "the number of distance-histogram bins is now deduced from the structure being calculated"},
        {"center", "structures are no longer automatically centered on the origin"},
        // the former [RigidBody] section: rigid-body optimization is configured from its script, not from a settings file
        {"iterations", "the iteration count is set by the script's parameter and loop elements"},
        {"bond_distance", "backbone adjacency is decided from the residue sequence, not from a distance threshold"},
        {"constraints", "rigid body constraints are now defined in the configuration script"},
        {"calibration_file", "rigid body calibration has been removed"},
    };
}

void settings::detail::parse_option(const std::string& name, const std::vector<std::string>& value) {
    if (!settings::io::detail::ISettingRef::get_stored_settings().contains(name)) {
        if (auto deprecated = deprecated_options.find(name); deprecated != deprecated_options.end()) {
            console::print_warning("settings::read: Ignoring deprecated option \"" + name + "\": " + deprecated->second + ".");
            return;
        }
        throw ausaxs::except::runtime_error("Unknown option: \"" + name + "\".");
    }
    settings::io::detail::ISettingRef::get_stored_settings()[name]->set(value);
}

bool settings::detail::is_comment_char(char c) {
    switch (c) {
        case '#':
        case ';':
        case '/':
        case '[':
            return true;
        default:
            return false;
    }
}

namespace {
    // the line naming the tool a settings file was written for, e.g. "tool debye"
    constexpr std::string_view owner_key = "tool";

    struct SettingsFile {
        std::string owner; // empty if the file names no tool
        std::vector<std::pair<std::string, std::vector<std::string>>> options;
    };

    // read the whole file before applying anything, so a file owned by another tool changes no setting
    SettingsFile parse_file(const ::io::ExistingFile& path) {
        std::ifstream input(path);
        if (!input.is_open()) {throw ausaxs::except::io_error("settings::read: Could not open setup file.");}

        SettingsFile file;
        std::string line;
        while (getline(input, line)) {
            if (line.empty()) {continue;}                                 // skip empty lines
            if (settings::detail::is_comment_char(line[0])) {continue;}   // skip comments

            auto tokens = utility::split_quoted(line, " \t");
            if (tokens.size() == 1) {
                console::print_text_minor("\tsettings::read: Skipping line: \"" + line + "\" as no value could be found.");
                continue;
            }
            std::string name = tokens[0];
            tokens.erase(tokens.begin());
            if (name == owner_key) {file.owner = tokens[0]; continue;}
            file.options.emplace_back(std::move(name), std::move(tokens));
        }
        return file;
    }

    void apply(const ::io::File& path, const SettingsFile& file) {
        console::print_info("Reading settings from file: \"" + path.str() + "\"");
        for (const auto& [name, value] : file.options) {settings::detail::parse_option(name, value);}
    }
}

void settings::read(const ::io::ExistingFile& path, const std::string& tool) {
    auto file = parse_file(path);
    if (!tool.empty() && !file.owner.empty() && file.owner != tool) {
        throw ausaxs::except::invalid_argument(
            "settings::read: \"" + path.str() + "\" is a settings file of \"ausaxs " + file.owner + "\", not of \"ausaxs " + tool + "\"."
        );
    }
    apply(path, file);
}

void settings::write(const ::io::File& path, const std::string& tool) {
    path.directory().create();
    std::ofstream output(path);
    if (!output.is_open()) {throw ausaxs::except::io_error("settings::write: Could not open setup file.");}

    output << "### Auto-generated settings file ###\n";
    if (!tool.empty()) {output << owner_key << " " << tool << "\n";}
    for (const auto& section : settings::io::SettingSection::get_sections()) {
        output << "\n[   " << section->name << "   ]\n";
        for (const auto& setting : section->settings) {
            auto value = setting->get();
            if (setting->requires_quoting()) {value = utility::quote_if_needed(value, " \t");}
            output << setting->names.front() << " " << value << std::endl;
        }
    }
}

std::string settings::file_name(const std::string& tool) {
    return "config." + tool + ".conf";
}

bool settings::discover(const ::io::Folder& path, const std::string& tool) {
    if (::io::File own(path, "config." + tool, ".conf"); own.exists()) { // file_name(tool)
        read(own, tool);
        return true;
    }

    static const std::vector<std::string> generic_names = {"settings", "setting", "setup", "config"};
    for (const auto& name : generic_names) {
        ::io::File file(path, name, ".txt");
        if (!file.exists()) {continue;}
        auto contents = parse_file(file);
        if (!contents.owner.empty() && contents.owner != tool) {
            console::print_text("Ignoring the settings file \"" + file.str() + "\" of \"ausaxs " + contents.owner + "\".");
            continue;
        }
        apply(file, contents);
        return true;
    }
    return false;
}
