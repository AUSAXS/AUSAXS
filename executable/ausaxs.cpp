// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#include <api/cli/cli_ausaxs.h>
#include <utility/Console.h>
#include <utility/Exceptions.h>

#include <exception>
#include <iostream>

int main(int argc, char const *argv[]) {
    std::ios_base::sync_with_stdio(false);

    // the tools catch what their runs throw; this catches whatever escapes them, such as errors while setting up their options
    try {
        return cli_ausaxs(argc, argv);
    } catch (const ausaxs::except::base&) {
        return 1; // our own exceptions already report themselves when thrown
    } catch (const std::exception& e) {
        ausaxs::console::print_warning(e.what());
        return 1;
    }
}
