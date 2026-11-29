// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#pragma once

#include <utility/ConsoleColor.h>

#include <string_view>

/**
 * All print functions prefix their text with the current indentation level, which is controlled by indent() and unindent(), or scoped by an increment_indent. 
 * A message is a single line: it may start with newlines, but must not contain any others. Print each line with its own call instead. 
 * Never insert manual tabs into console messages; indent instead, so anything printed in between respects the nesting. 
 */
namespace ausaxs::console {
    /**
     * @brief Print a critical message. This will always be printed. 
     */
    void print_critical(std::string_view text, color::color text_color = color::red);

    /**
     * @brief Print further critical text. This will always be printed. 
     */
    void print_text_critical(std::string_view text, color::color text_color = color::white);

    /**
     * @brief Print a warning message. This will only be printed if warnings are enabled. 
     */
    void print_warning(std::string_view text, color::color text_color = color::red);

    /**
     * @brief Print a success message. This will only be printed if verbose output is enabled.
     */
    void print_success(std::string_view text, color::color text_color = color::green);

    /**
     * @brief Print a failure message. This will only be printed if verbose output is enabled.
     */
    void print_failure(std::string_view text, color::color text_color = color::red);

    /**
     * @brief Print a info message. This will only be printed if verbose output is enabled.
     */
    void print_info(std::string_view text, color::color text_color = color::lightblue);

    /**
     * @brief Print a text message. This will only be printed if verbose output is enabled.
     */
    void print_text(std::string_view text, color::color text_color = color::white);

    /**
     * @brief Print a minor text message. This will only be printed if minor messages are enabled.
     */
    void print_text_minor(std::string_view text, color::color text_color = color::white);

    /**
     * @brief Add another indentation level to all console output.
     */
    void indent(int level = 1);

    /**
     * @brief Remove an indentation level from all console output.
     */
    void unindent(int level = 1);

    /**
     * @brief Indent all console output for the lifetime of this object. 
     *        Prefer this over manual indent() / unindent() pairs, since it also unindents when an exception leaves the scope. 
     */
    struct increment_indent {
        explicit increment_indent(int level = 1);
        ~increment_indent();
        increment_indent(const increment_indent&) = delete;
        increment_indent& operator=(const increment_indent&) = delete;

        private:
            int level;
    };
}
