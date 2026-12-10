// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#pragma once

#include <string>
#include <string_view>
#include <vector>

namespace ausaxs::utility {
    /**
     * @brief Remove all spaces from the string.
     */
    std::string remove_spaces(std::string s);

    /**
     * @brief Remove quotation marks from both ends of a string. 
     *        If the string is not enclosed in quotation marks, it is returned unchanged.
     */
    std::string remove_quotation_marks(std::string s);

    /**
     * @brief Convert a string to lowercase.
     */
    std::string to_lowercase(std::string_view s);

    /**
     * @brief Round a double to a given number of decimal places.
     */
    std::string round_double(double d, int decimals);

    /**
     * @brief The shortest representation of a double that reads back as the same double.
     */
    std::string to_exact_string(double value);

    /**
     * @brief Split a string at a given delimiter.
     *        Consecutive delimiters are treated as a single delimiter. 
     */
    std::vector<std::string> split(std::string_view s, char delimiter);

    /**
     * @brief Split a string at the given delimiters.
     *        Consecutive delimiters are treated as a single delimiter. 
     */
    std::vector<std::string> split(std::string_view s, std::string_view delimiters);

    /**
     * @brief Split a string at the given delimiters, keeping quoted sections intact.
     *        Consecutive delimiters are treated as a single delimiter.
     *
     * @param comment If non-zero, an occurrence of this character outside quotes starts a comment,
     *                and the remainder of the string is discarded.
     */
    std::vector<std::string> split_quoted(std::string_view s, std::string_view delimiters, char comment = '\0');

    /**
     * @brief Enclose a string in double quotes if it contains any of the given delimiters, so that split_quoted
     *        reads it back as a single token. An empty string is quoted as well, since it would otherwise produce no
     *        token at all. Other strings without delimiters are returned unchanged.
     */
    std::string quote_if_needed(std::string_view s, std::string_view delimiters);

    /**
     * @brief Join a vector of strings into a single string. The separator will be inserted after each element except the last.
     */
    std::string join(const std::vector<std::string>& v, std::string_view separator);

    /**
     * @brief Remove all occurrences of the characters in 'remove' from the string. 
     */
    std::string remove_all(std::string_view s, std::string_view remove);

    /**
     * @brief Remove all leading occurrences of the characters in 'remove' from the string. 
     */
    std::string_view remove_leading(std::string_view s, std::string_view remove);

    /**
     * @brief Remove all trailing occurrences of the characters in 'remove' from the string. 
     */
    std::string_view remove_trailing(std::string_view s, std::string_view remove);

    /**
     * @brief Remove all leading and trailing occurrences of the characters in 'remove' from the string. 
     */
    std::string_view remove_leading_and_trailing(std::string_view s, std::string_view remove);

    /**
     * @brief Parse a string as a boolean value.
     *        The following strings are considered true: "true", "yes", "1", and their upper-case variants.
     *        The following strings are considered false: "false", "no", "0", and their upper-case variants.
     *        Other input will throw an exception.
     */
    bool parse_bool(std::string_view s);

    /**
     * @brief Check if a string can be interpreted as a number.
     *        std::stod is guaranteed to succeed.
     */
    bool isnumeric(std::string_view s);

    /**
     * @brief Check if a string can be interpreted as an integer.
     *        std::stoi is guaranteed to succeed.
     */
    bool isinteger(std::string_view s);

    /**
     * @brief True if the character is a digit, false otherwise. 
     */
    bool isdigit(char c);

    /**
     * @brief True if the character is an alphabetic character, false otherwise.
     */
    bool isalpha(char c);
}