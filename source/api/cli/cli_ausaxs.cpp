// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#include <api/cli/cli_ausaxs.h>

#include <api/cli/cli_debye.h>
#include <api/cli/cli_em_fitter.h>
#include <api/cli/cli_gpu.h>
#include <api/cli/cli_rigidbody.h>
#include <api/cli/cli_sans_fitter.h>
#include <api/cli/cli_saxs_fitter.h>
#include <constants/Version.h>
#include <utility/Console.h>

#include <algorithm>
#include <cstdio>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

using namespace ausaxs;

namespace {
    enum class Tool {SAXS, SANS, Debye, EM, Rigidbody, GPU};
    const std::unordered_map<std::string, Tool> tool_map {
        {"fit", Tool::SAXS},
        {"saxs", Tool::SAXS},
        {"sans", Tool::SANS},
        {"debye", Tool::Debye},
        {"em", Tool::EM},
        {"rigidbody", Tool::Rigidbody},
        {"gpu", Tool::GPU},
    };

    // tools listed in the help text, in order
    std::vector<std::pair<std::string, std::string>> listed_tools {
        {"fit",       "Fit SAXS data to a structure"},
        {"sans",      "Fit SANS data to a structure"},
        {"debye",     "Calculate the Debye scattering of a structure, without solvent"},
        {"em",        "Fit EM map to SAXS data"},
        {"rigidbody", "Rigid-body optimization"},
        {"gpu",       "Install or check the GPU backend"},
    };

    void print_help() {
        std::size_t width = 0;
        for (const auto& [name, _] : listed_tools) {width = std::max(width, name.size());}

        console::print_text("\nUsage: ausaxs <tool> [options]");
        console::print_text("\nAvailable tools:");
        for (const auto& [name, description] : listed_tools) {
            console::print_text("  " + name + std::string(width - name.size() + 2, ' ') + "- " + description);
        }
        console::print_text("\nFor tool-specific help:");
        console::print_text("  ausaxs <tool> --help");
    }
}

int cli_ausaxs(int argc, char const *argv[]) {
    if (argc < 2) {
        print_help();
        return 1;
    }

    std::string tool = argv[1];
    if (tool == "-h" || tool == "--help") {
        print_help();
        return 0;
    }
    if (tool == "-v" || tool == "--version") {
        console::print_text(constants::version);
        return 0;
    }
    if (tool == "--licence" || tool == "--license") {
        console::print_text(constants::licence);
        return 0;
    }
    if (!tool_map.contains(tool)) {
        console::print_warning("Unknown tool: " + tool);
        print_help();
        return 1;
    }

    switch (tool_map.at(tool)) {
        case Tool::SAXS:
            return cli_saxs_fitter(argc-1, argv+1);
        case Tool::SANS:
            return cli_sans_fitter(argc-1, argv+1);
        case Tool::Debye:
            return cli_debye(argc-1, argv+1);
        case Tool::EM:
            return cli_em_fitter(argc-1, argv+1);
        case Tool::Rigidbody:
            return cli_rigidbody(argc-1, argv+1);
        case Tool::GPU:
            return cli_gpu(argc-1, argv+1);
    }
    return 1;
}

void cli_ausaxs_add_tool(char const* name, char const* description) {
    auto it = std::ranges::find(listed_tools, std::string(name), &std::pair<std::string, std::string>::first);
    if (it != listed_tools.end()) {
        it->second = description;
    } else {
        listed_tools.emplace_back(name, description);
    }
}
