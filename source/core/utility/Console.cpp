// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#include <utility/Console.h>

#include <settings/GeneralSettings.h>
#include <utility/ConsoleColor.h>
#include <utility/Logging.h>

#include <cassert>
#include <string>

using namespace ausaxs;

namespace {
    std::string indentation;
    bool minor_messages = true;

    // Insert the current indentation after any leading newlines. Messages must otherwise be a single line.
    std::string indented(std::string_view text) {
        std::size_t start = text.find_first_not_of('\n');
        if (start == std::string_view::npos) {return std::string(text);}
        assert(text.find('\n', start) == std::string_view::npos && "console: a message cannot contain newlines except leading ones; print each line separately.");
        return std::string(text.substr(0, start)) + indentation + std::string(text.substr(start));
    }
}

void console::indent(int level) {
    indentation += std::string(level, '\t');
}

void console::unindent(int level) {
    assert(level <= static_cast<int>(indentation.size()) && "console::unindent: cannot unindent console output below 0.");
    indentation.resize(indentation.size() - level);
}

console::increment_indent::increment_indent(int level) : level(level) {
    console::indent(level);
}

console::increment_indent::~increment_indent() {
    console::unindent(level);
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
