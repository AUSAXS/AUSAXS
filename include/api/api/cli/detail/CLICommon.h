// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#pragma once

#include <io/ExistingFile.h>
#include <io/Folder.h>

#include <CLI/CLI.hpp>

#include <functional>
#include <optional>
#include <string>

/**
 * @brief The command-line options and setup shared by the structure-based tools (fit, sans, debye, ...).
 *        Each function registers one group of options on a tool's CLI::App; the tool decides which groups it offers.
 */
namespace ausaxs::cli {
    /**
     * @brief The state of the config subcommand. It must outlive the CLI::App it is registered on.
     */
    struct ConfigOptions {
        io::ExistingFile file;
        bool save = false;
        CLI::Option* file_option = nullptr;
        std::string tool; // the tool name of the settings files, e.g. "debye" for config.debye.conf
    };

    /**
     * @brief Register the top-level options of every tool: --output, --licence, --version, --threads and --gpu.
     */
    void add_general_options(CLI::App& app, const std::string& default_output);

    /**
     * @brief Register the top-level options of the tools that read atomic structures: --allow-unknown-atoms, --allow-unknown-residues
     *        and --offline (unknown residues may otherwise be downloaded).
     */
    void add_structure_options(CLI::App& app);

    /**
     * @brief Register the config subcommand: --file, --save and --log.
     *
     * @param tool The name of the tool on the command line, e.g. "fit". It owns the settings files the tool writes.
     * @param log_name The name of the log file.
     */
    void add_config_subcommand(CLI::App& app, ConfigOptions& config, const std::string& tool, const std::string& log_name);

    /**
     * @brief Register the data subcommand for a measurement file: --qmin, --qmax, --unit, --skip, --rebin and --weighted-bins.
     *
     * @param data_name The kind of data the tool fits, e.g. "SAXS", used in the help text.
     */
    CLI::App* add_data_subcommand(CLI::App& app, const std::string& data_name);

    /**
     * @brief Register the options for reading a measurement file, --unit and --skip, on a subcommand. 
     *        Unlike add_data_subcommand, this leaves the q-range settings alone.
     */
    void add_measurement_options(CLI::App* sub);

    /**
     * @brief Register the molecule subcommand: --use-occupancy.
     */
    CLI::App* add_molecule_subcommand(CLI::App& app);

    /**
     * @brief Register the hydrogens subcommand: --keep and --force-field-names.
     */
    CLI::App* add_hydrogens_subcommand(CLI::App& app);

    /**
     * @brief Register the neutron solvent options --d2o and --exchange on a subcommand.
     */
    void add_neutron_solvent_options(CLI::App* sub);

    /**
     * @brief Register the grid --width option on a subcommand. It sets both the grid cell width and the width of the
     *        grid-based excluded volume dummy atoms, so the dummies sit on every grid cell. 
     */
    void add_grid_width_option(CLI::App* sub);

    /**
     * @brief Parse the command line and apply the settings in order of priority: the tool's defaults, then a settings file if one
     *        was given with config --file or is discovered, and finally the command line again. With config --save, the result
     *        is written to the tool's settings file (see settings::file_name) in the current directory.
     *
     * @param discover_dir The folder to look for a settings file in when none was given. Called after the first parse.
     *                     If empty, no settings file is looked for.
     * @param tool_defaults Sets the settings this tool defaults differently from the other tools. Called after the first parse, so it
     *                      may overwrite the command line, which is parsed again afterwards.
     * @return The exit code if the program should stop (e.g. after --help or a parse error), otherwise nothing.
     */
    std::optional<int> parse(
        CLI::App& app, int argc, char const* const* argv, const ConfigOptions& config,
        const std::function<io::Folder()>& discover_dir = {}, const std::function<void()>& tool_defaults = {}
    );

    /**
     * @brief Print the neutron solvent and the exchange efficiency the calculation assumes.
     */
    void print_neutron_solvent();
}
