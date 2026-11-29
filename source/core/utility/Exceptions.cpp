// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#include <math/Exceptions.h>

#include <utility/Console.h>

using namespace ausaxs::math::except;

namespace {
    // console messages are single lines, so report a multi-line message line by line, with the continuation lines indented under the first
    void report(std::string_view msg) {
        std::size_t end = msg.find('\n', msg.find_first_not_of('\n')); // leading newlines belong to the first line
        ausaxs::console::print_critical(msg.substr(0, end));
        ausaxs::console::increment_indent guard;
        while (end != std::string_view::npos) {
            std::size_t start = end + 1;
            end = msg.find('\n', start);
            ausaxs::console::print_critical(msg.substr(start, end - start));
        }
    }
}

base::base(const char* msg) : msg(msg) {
    report(this->msg);
}

base::base(std::string msg) : msg(std::move(msg)) {
    report(this->msg);
}

const char* base::what() const noexcept {return msg.data();}