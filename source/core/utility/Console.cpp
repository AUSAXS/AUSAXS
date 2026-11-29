// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#include <utility/Console.h>

#include <settings/GeneralSettings.h>
#include <utility/ConsoleColor.h>
#include <utility/Logging.h>

#include <algorithm>
#include <string>

using namespace ausaxs;

namespace {
    std::string indentation;
    bool minor_messages = true;

    // Prefix every non-empty line of the text with the current indentation, so multi-line messages stay aligned.
    std::string indented(std::string_view text) {
        if (indentation.empty()) {return std::string(text);}
        std::string result;
        result.reserve(text.size() + indentation.size());
        bool line_start = true;
        for (char c : text) {
            if (line_start && c != '\n') {result += indentation;}
            result += c;
            line_start = c == '\n';
        }
        return result;
    }
}

void console::indent(int level) {
    indentation += std::string(level, '\t');
}

void console::unindent(int level) {
    if (static_cast<int>(indentation.size()) < level) {
        throw ausaxs::except::runtime_error("Cannot unindent console output below 0.");
    }
    indentation.resize(indentation.size() - level);
}

console::increment_indent::increment_indent(int level) : level(level) {
    console::indent(level);
}

console::increment_indent::~increment_indent() {
    // never throw from a destructor; an unbalanced manual unindent inside the scope is a bug, but not worth a terminate
    indentation.resize(indentation.size() - std::min<std::size_t>(level, indentation.size()));
}

void console::print_critical(std::string_view text, color::color text_color) {
    logging::log_critical(text);
    console::print(indented(text), text_color);
}

void console::print_text_critical(std::string_view text, color::color text_color) {
    logging::log_critical(text);
    console::print(indented(text), text_color);
}

void console::print_warning(std::string_view text, color::color text_color) {
    logging::log_console(text);
    if (!settings::general::warnings) {return;}
    console::print(indented(text), text_color);
}

void console::print_success(std::string_view text, color::color text_color) {
    logging::log_console(text);
    if (!settings::general::verbose) {return;}
    console::print(indented(text), text_color);
}

void console::print_failure(std::string_view text, color::color text_color) {
    logging::log_console(text);
    if (!settings::general::verbose) {return;}
    console::print(indented(text), text_color);
}

void console::print_info(std::string_view text, color::color text_color) {
    logging::log_console(text);
    if (!settings::general::verbose) {return;}
    console::print(indented(text), text_color);
}

void console::print_text(std::string_view text, color::color text_color) {
    logging::log_console(text);
    if (!settings::general::verbose) {return;}
    console::print(indented(text), text_color);
}

void console::print_text_minor(std::string_view text, color::color text_color) {
    logging::log_console(text);
    if (!minor_messages || !settings::general::verbose) {return;}
    console::print(indented(text), text_color);
}
