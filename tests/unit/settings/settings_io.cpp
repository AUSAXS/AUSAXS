// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#include <catch2/catch_test_macros.hpp>

#include <settings/GeneralSettings.h>
#include <settings/GridSettings.h>
#include <settings/SettingRef.h>
#include <settings/SettingsIO.h>

#include <io/File.h>
#include <io/Folder.h>
#include <support/temp_file.h>

#include <filesystem>
#include <string>

using namespace ausaxs;

struct SettingsIOFixture {
    // write the current settings to a scratch file, clear the output setting, and read them back
    static std::string round_trip(const std::string& value) {
        settings::general::output = value;
        test::TempFile file(".txt");
        settings::write(file);
        settings::general::output = "";
        settings::read(file);
        return settings::general::output.value;
    }
};

// The output folder is a path, and a path may contain spaces. settings::read splits on whitespace,
// so settings::write has to quote such a value for it to survive the round trip.
TEST_CASE_METHOD(SettingsIOFixture, "settings: string values round-trip through write/read") {
    SECTION("no spaces") {
        CHECK(round_trip("output/saxs_fitter/") == "output/saxs_fitter");
    }

    SECTION("spaces") {
        CHECK(round_trip("my output/saxs fitter/") == "my output/saxs fitter");
    }

    SECTION("windows path with spaces") {
        CHECK(round_trip("C:\\Users\\John Doe\\out\\") == "C:\\Users\\John Doe\\out\\");
    }
}

// An empty value must survive too. Written bare it is a line with no value, which settings::read skips, so the setting
// silently kept whatever it held before the read - a non-empty default, in practice.
TEST_CASE("settings: an empty string value round-trips through write/read") {
    settings::general::gpu_library = "";
    test::TempFile file(".txt");
    settings::write(file);
    settings::general::gpu_library = "not/empty/";
    settings::read(file);
    CHECK(settings::general::gpu_library == "");
}

// a double was written with std::to_string's fixed 6 decimals, so 2.5e-7 read back as 0
TEST_CASE("settings: doubles round-trip exactly through write/read") {
    for (double value : {2.5e-7, 0.0123456789, 1.0/3}) {
        settings::grid::water_scaling = value;
        test::TempFile file(".txt");
        settings::write(file);
        settings::grid::water_scaling = 1;
        settings::read(file);
        CHECK(settings::grid::water_scaling == value);
    }
}

// the Python wrapper casts get() by type(), so every registered setting must report one
TEST_CASE("settings: every setting reports a type") {
    for (const auto& [name, setting] : settings::io::detail::ISettingRef::get_stored_settings()) {
        INFO(name);
        CHECK_NOTHROW(setting->type());
    }
}

TEST_CASE_METHOD(SettingsIOFixture, "settings: a hand-written quoted path is read as one value") {
    test::TempFile file(".txt", "output \"C:\\my folder\\out\\\"\n");
    settings::general::output = "";
    settings::read(file);
    CHECK(settings::general::output == "C:\\my folder\\out\\");
}

// Removed options stay parseable so that old settings files keep working; anything else is a typo.
TEST_CASE("settings: deprecated options are ignored, unknown options throw") {
    SECTION("deprecated") {
        test::TempFile file(".txt", "center true\n");
        CHECK_NOTHROW(settings::read(file));
    }

    SECTION("unknown") {
        test::TempFile file(".txt", "not_a_setting true\n");
        CHECK_THROWS(settings::read(file));
    }
}

// A saved settings file includes the defaults of the tool that wrote it, so it must not leak into another tool.
TEST_CASE("settings: a settings file belongs to the tool that wrote it") {
    settings::general::output = "debye_output";
    test::TempFile file(".conf");
    settings::write(file, "debye");

    SECTION("the owner reads it") {
        settings::general::output = "";
        CHECK_NOTHROW(settings::read(file, "debye"));
        CHECK(settings::general::output == "debye_output");
    }

    SECTION("another tool is refused without changing any setting") {
        settings::general::output = "";
        CHECK_THROWS(settings::read(file, "fit"));
        CHECK(settings::general::output == "");
    }

    SECTION("no owner check without a tool") {
        settings::general::output = "";
        CHECK_NOTHROW(settings::read(file));
        CHECK(settings::general::output == "debye_output");
    }
}

TEST_CASE("settings: a hand-written file without an owner applies to every tool") {
    test::TempFile file(".txt", "output hand_written\n");
    settings::general::output = "";
    CHECK_NOTHROW(settings::read(file, "fit"));
    CHECK(settings::general::output == "hand_written");
}

TEST_CASE("settings: discover prefers the tool's own file and skips files of other tools") {
    io::Folder folder("temp/ausaxs_test_" + test::detail::unique_tag());
    folder.create();
    auto write_file = [&] (const std::string& name, const std::string& contents) {io::File(folder.str() + "/" + name).create(contents);};

    SECTION("a generic file of another tool is skipped") {
        write_file("settings.txt", "tool debye\noutput debye_output\n");
        settings::general::output = "";
        CHECK_FALSE(settings::discover(folder, "fit"));
        CHECK(settings::general::output == "");
    }

    SECTION("a generic file without an owner is used") {
        write_file("settings.txt", "output generic\n");
        CHECK(settings::discover(folder, "fit"));
        CHECK(settings::general::output == "generic");
    }

    SECTION("the tool's own file wins over a generic one") {
        write_file("settings.txt", "output generic\n");
        write_file(settings::file_name("fit"), "tool fit\noutput own\n");
        CHECK(settings::discover(folder, "fit"));
        CHECK(settings::general::output == "own");
    }

    std::filesystem::remove_all(folder.str());
}
