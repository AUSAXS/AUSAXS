// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#include <catch2/catch_test_macros.hpp>

#include <gpu/GPUInstaller.h>
#include <gpu/GPULoader.h>
#include <io/File.h>
#include <io/Folder.h>
#include <settings/GeneralSettings.h>

#include <string>
#include <utility>
#include <vector>

#include <miniz.h>

using namespace ausaxs;

namespace {
    // Points the cache, and with it the install folder, at a fresh temporary folder. CTest runs each test case as its own process,
    // in parallel with the others, so every test case needs a folder of its own.
    struct TempCache {
        explicit TempCache(std::string_view name) : root("temp/tests/gpu_installer/" + std::string(name)), previous(settings::general::cache) {
            root.remove();
            settings::general::cache = root.path() + "/";
        }
        ~TempCache() {
            settings::general::cache = previous;
            root.remove();
        }

        // a file or folder inside the install folder
        io::File file(std::string_view relative) const {return folder.path() + "/" + std::string(relative);}
        io::Folder dir(std::string_view relative) const {return folder.path() + "/" + std::string(relative);}

        io::Folder root;
        io::Folder folder = root.path() + "/gpu";
        io::Folder staging = root.path() + "/gpu.staging";
        io::File record = root.path() + "/gpu.record";
        io::File toggle = root.path() + "/.autotoggle_gpu";
        std::string library{gpu::GPULoader::library_name()};
        std::string previous;
    };

    void write_record(const io::File& record, const std::vector<std::string>& entries) {
        std::string contents;
        for (const auto& entry : entries) {contents += entry + "\n";}
        record.create(contents);
    }

    // A zip shaped like a real backend package. The library is not a real one, so it always fails the load test.
    io::File make_backend_zip(const io::File& zip) {
        zip.directory().create();
        mz_zip_archive archive{};
        REQUIRE(mz_zip_writer_init_file(&archive, zip.path().c_str(), 0));
        std::string content = "not a library";
        for (const std::string& name : {std::string(gpu::GPULoader::library_name()), std::string("hipSYCL/plugin.so")}) {
            REQUIRE(mz_zip_writer_add_mem(&archive, name.c_str(), content.data(), content.size(), MZ_DEFAULT_COMPRESSION));
        }
        REQUIRE(mz_zip_writer_finalize_archive(&archive));
        REQUIRE(mz_zip_writer_end(&archive));
        return zip;
    }
}

TEST_CASE("installer::installed_library") {
    TempCache temp("installed_library");

    SECTION("an incomplete installation is ignored") {
        CHECK(gpu::installer::installed_library().empty());
        CHECK(gpu::installer::installed_source().empty());

        // the library, but no settings file: the installation did not finish
        temp.file(temp.library).create();
        CHECK(gpu::installer::installed_library().empty());
        CHECK(gpu::installer::installed_source().empty());

        // a settings file, but no library
        temp.file(temp.library).remove();
        temp.file("settings.txt").create("source https://example.org/backend.zip\ndevice cuda: NVIDIA GeForce RTX 3050\n");
        CHECK(gpu::installer::installed_library().empty());
        CHECK(gpu::installer::installed_device().empty());
    }

    SECTION("a finished installation is found") {
        temp.file(temp.library).create();
        temp.file("settings.txt").create("source https://example.org/backend.zip\ndevice cuda: NVIDIA GeForce RTX 3050\n");
        CHECK(gpu::installer::installed_library().path() == temp.file(temp.library).path());
        CHECK(gpu::installer::installed_source() == "https://example.org/backend.zip");
        CHECK(gpu::installer::installed_device() == "cuda: NVIDIA GeForce RTX 3050");

        // one that found no GPU, or predates choosing one, has no chosen device
        temp.file("settings.txt").create("source https://example.org/backend.zip\n");
        CHECK(gpu::installer::installed_source() == "https://example.org/backend.zip");
        CHECK(gpu::installer::installed_device().empty());
    }

    SECTION("every key but the installation's own sets a tuning constant") {
        temp.file(temp.library).create();
        temp.file("settings.txt").create(
            "# tuned by hand\n"
            "source https://example.org/backend.zip\n"
            "\n"
            "device   hip: AMD Radeon RX 9070 XT  \r\n"
            "  histogram_replicas\t8\n"
            "low_priority false\n"
        );
        CHECK(gpu::installer::installed_device() == "hip: AMD Radeon RX 9070 XT");
        CHECK(gpu::installer::settings().size() == 4);

        auto tuning = gpu::installer::tuning();
        gpu::abi::Tuning expected;
        expected.histogram_replicas = 8;
        expected.low_priority = false;
        CHECK(tuning == expected);
        CHECK(gpu::installer::tuning_lines(tuning) == std::vector<std::string>{"histogram_replicas 8", "low_priority false"});
        CHECK(gpu::installer::tuning_lines(gpu::abi::Tuning{}).empty());
    }

    SECTION("a tuning line that is not valid is skipped") {
        temp.file(temp.library).create();
        temp.file("settings.txt").create(
            "source https://example.org/backend.zip\n"
            "tile_columns 300\n"       // not a power of two
            "kernel_queues 0\n"        // below 1
            "histogram_replicas 8x\n"  // not a whole number
            "low_priority maybe\n"
            "replicas 4\n"             // no such constant
            "tiles_per_compute_unit 4\n"
        );
        gpu::abi::Tuning expected;
        expected.tiles_per_compute_unit = 4;
        CHECK(gpu::installer::tuning() == expected);
        CHECK(gpu::abi::tuning_error(gpu::installer::tuning()) == nullptr);
    }
}

TEST_CASE("installer::remove") {
    TempCache temp("remove");

    SECTION("without a record, only an empty folder is removed") {
        CHECK_FALSE(gpu::installer::remove());

        temp.folder.create();
        CHECK_FALSE(gpu::installer::remove());
        CHECK_FALSE(temp.folder.exists());

        temp.file(temp.library).create();
        CHECK_THROWS(gpu::installer::remove());
        CHECK(temp.file(temp.library).exists());
    }

    SECTION("an installation is removed, along with its record") {
        temp.file(temp.library).create();
        temp.file("hipSYCL/plugin.so").create();
        write_record(temp.record, {temp.library, "hipSYCL", "hipSYCL/plugin.so"});
        CHECK(gpu::installer::remove());
        CHECK_FALSE(temp.folder.exists());
        CHECK_FALSE(temp.record.exists());
    }

    SECTION("files that were not installed are kept, along with the folders holding them") {
        temp.file(temp.library).create();
        temp.file("hipSYCL/plugin.so").create();
        temp.file("hipSYCL/mine.txt").create();
        temp.file("notes.txt").create();
        write_record(temp.record, {temp.library, "hipSYCL", "hipSYCL/plugin.so"});
        CHECK(gpu::installer::remove());
        CHECK_FALSE(temp.file(temp.library).exists());
        CHECK_FALSE(temp.file("hipSYCL/plugin.so").exists());
        CHECK(temp.file("hipSYCL/mine.txt").exists());
        CHECK(temp.file("notes.txt").exists());
        CHECK_FALSE(temp.record.exists());
    }
}

TEST_CASE("installer::enabled") {
    TempCache temp("enabled");

    SECTION("cannot be turned on without an installation, and a leftover toggle does nothing") {
        temp.toggle.create();
        CHECK_FALSE(gpu::installer::enabled());
        CHECK_THROWS(gpu::installer::set_enabled(true));
    }

    SECTION("turned on and off, leaving the installation alone") {
        temp.file(temp.library).create();
        temp.file("settings.txt").create("source https://example.org/backend.zip\n");
        write_record(temp.record, {temp.library, "settings.txt"});
        CHECK_FALSE(gpu::installer::enabled());
        CHECK_THROWS(gpu::installer::set_enabled(true)); // no GPU has been chosen
        CHECK_FALSE(gpu::installer::enabled());

        temp.file("settings.txt").create("source https://example.org/backend.zip\ndevice cuda: NVIDIA GeForce RTX 3050\n");
        gpu::installer::set_enabled(true);
        CHECK(gpu::installer::enabled());

        gpu::installer::set_enabled(false);
        CHECK_FALSE(gpu::installer::enabled());
        CHECK(temp.file(temp.library).exists());

        gpu::installer::set_enabled(true);
        CHECK(gpu::installer::remove());
        CHECK_FALSE(temp.toggle.exists());
    }
}

TEST_CASE("installer::select_device") {
    TempCache temp("select_device");
    CHECK_FALSE(gpu::installer::select_device()); // nothing installed

    // an installation that cannot be loaded is left as it was
    temp.file(temp.library).create();
    temp.file("settings.txt").create("source https://example.org/backend.zip\ndevice cuda: NVIDIA GeForce RTX 3050\n");
    write_record(temp.record, {temp.library, "settings.txt"});
    gpu::installer::set_enabled(true);
    CHECK_FALSE(gpu::installer::select_device());
    CHECK(temp.file(temp.library).exists());
    CHECK(gpu::installer::installed_source() == "https://example.org/backend.zip");
    CHECK(gpu::installer::installed_device() == "cuda: NVIDIA GeForce RTX 3050");
    CHECK(gpu::installer::enabled());
}

TEST_CASE("installer::install") {
    TempCache temp("install");

    SECTION("a file that is neither a zip nor a shared library, or a zip that cannot be unpacked, is rejected, and leaves nothing behind") {
        for (const std::string& name : {std::string("not_a.zip"), std::string("libCatch2.a")}) {
            io::File file = temp.root.path() + "/" + name;
            file.create();
            CHECK_THROWS(gpu::installer::install(file.path()));
            CHECK_FALSE(temp.folder.exists());
            CHECK_FALSE(temp.staging.exists());
            CHECK_FALSE(temp.record.exists());
        }
    }

    SECTION("an existing path that is not from an earlier installation is never replaced") {
        auto zip = make_backend_zip(temp.root.path() + "/downloads/backend.zip");
        temp.file("hipSYCL/mine.txt").create();
        CHECK_THROWS(gpu::installer::install(zip.path()));
        CHECK(temp.file("hipSYCL/mine.txt").exists());
        CHECK_FALSE(temp.file(temp.library).exists());
        CHECK_FALSE(temp.staging.exists());
    }

    SECTION("an earlier installation is replaced, and a backend that fails to load is removed again, keeping other files") {
        auto zip = make_backend_zip(temp.root.path() + "/downloads/backend.zip");
        temp.file(temp.library).create(); // also in the new backend, but recorded, so it may be replaced
        temp.file("old.so").create();
        temp.file("notes.txt").create();
        write_record(temp.record, {temp.library, "old.so"});
        CHECK_THROWS(gpu::installer::install(zip.path())); // the fake library fails the load test
        CHECK_FALSE(temp.file("old.so").exists());
        CHECK_FALSE(temp.file(temp.library).exists());
        CHECK_FALSE(temp.dir("hipSYCL").exists());
        CHECK(temp.file("notes.txt").exists());
        CHECK_FALSE(temp.record.exists());
        CHECK_FALSE(temp.staging.exists());
    }
}
