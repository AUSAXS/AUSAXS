#include <catch2/catch_test_macros.hpp>

#include <settings/GeneralSettings.h>
#include <utility/Console.h>

#include <functional>
#include <regex>
#include <sstream>
#include <string>

using namespace ausaxs;

namespace {
    // run the function with std::cout captured, and return what it printed without the colour codes
    std::string capture(const std::function<void()>& f) {
        std::stringstream ss;
        auto* original = std::cout.rdbuf(ss.rdbuf());
        try {
            f();
        } catch (...) {
            std::cout.rdbuf(original);
            throw;
        }
        std::cout.rdbuf(original);
        return std::regex_replace(ss.str(), std::regex("\033\\[[0-9;]*m"), "");
    }
}

TEST_CASE("console: indentation") {
    settings::general::verbose = true;
    settings::general::warnings = true;

    SECTION("every message type follows the indentation") {
        console::increment_indent guard;
        CHECK(capture([] {console::print_text("a");}) == "\ta\n");
        CHECK(capture([] {console::print_text_minor("a");}) == "\ta\n");
        CHECK(capture([] {console::print_info("a");}) == "\ta\n");
        CHECK(capture([] {console::print_success("a");}) == "\ta\n");
        CHECK(capture([] {console::print_failure("a");}) == "\ta\n");
        CHECK(capture([] {console::print_warning("a");}) == "\ta\n");
        CHECK(capture([] {console::print_critical("a");}) == "\ta\n");
        CHECK(capture([] {console::print_text_critical("a");}) == "\ta\n");
    }

    SECTION("every line of a multi-line message is indented, but empty lines are left empty") {
        console::indent(2);
        CHECK(capture([] {console::print_text("\na\nb");}) == "\n\t\ta\n\t\tb\n");
        console::unindent(2);
    }

    SECTION("the guard unindents when its scope is left, also by an exception") {
        try {
            console::increment_indent guard;
            throw std::runtime_error("test");
        } catch (const std::runtime_error&) {}
        CHECK(capture([] {console::print_text("a");}) == "a\n");
    }

    SECTION("guards nest") {
        console::increment_indent outer;
        {
            console::increment_indent inner(2);
            CHECK(capture([] {console::print_text("a");}) == "\t\t\ta\n");
        }
        CHECK(capture([] {console::print_text("a");}) == "\ta\n");
    }

    SECTION("cannot unindent below zero") {
        console::indent();
        CHECK_THROWS(console::unindent(2));
        console::unindent();
    }
}
