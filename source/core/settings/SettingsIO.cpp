// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#include <settings/SettingsIO.h>

#include <settings/SettingsIORegistry.h>
#include <utility/Console.h>
#include <utility/StringUtils.h>

#include <algorithm>
#include <fstream>
#include <unordered_map>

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

void settings::read(const ::io::ExistingFile& path) {
    console::print_info("Reading settings from file: \"" + path.str() + "\"");
    console::increment_indent guard;

    std::ifstream input(path);
    if (!input.is_open()) {throw ausaxs::except::io_error("settings::read: Could not open setup file.");}

    std::string line; 
    while (getline(input, line)) {
        if (line.empty()) {continue;}                       // skip empty lines
        if (detail::is_comment_char(line[0])) {continue;}   // skip comments

        auto tokens = utility::split_quoted(line, " \t");
        if (tokens.size() == 1) {
            console::print_text_minor("settings::read: Skipping line: \"" + line + "\" as no value could be found.");
            continue;
        }
        std::string name = tokens[0];
        tokens.erase(tokens.begin());
        detail::parse_option(name, tokens);
    }
}

void settings::write(const ::io::File& path) {
    path.directory().create();
    std::ofstream output(path);
    if (!output.is_open()) {throw ausaxs::except::io_error("settings::write: Could not open setup file.");}

    output << "### Auto-generated settings file ###\n";
    for (const auto& section : settings::io::SettingSection::get_sections()) {
        output << "\n[   " << section->name << "   ]\n";
        for (const auto& setting : section->settings) {
            auto value = setting->get();
            if (setting->requires_quoting()) {value = utility::quote_if_needed(value, " \t");}
            output << setting->names.front() << " " << value << std::endl;
        }
    }
}

bool settings::discover(const ::io::Folder& path) {
    static const std::vector<std::string> valid_names = {"settings", "setting", "setup", "config"};
    return std::ranges::any_of(valid_names, [&path] (const std::string& e) {
        ::io::File file(path, e, ".txt");
        if (!file.exists()) {return false;}
        settings::read(file);
        return true;
    });
}