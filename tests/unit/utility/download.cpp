#include <catch2/catch_test_macros.hpp>

#include <constants/Constants.h>
#include <io/Folder.h>
#include <residue/ResidueStorage.h>
#include <settings/GeneralSettings.h>
#include <utility/Download.h>

#include <support/temp_file.h>

#include <filesystem>
#include <fstream>
#include <iterator>
#include <string>
#include <utility>
#include <vector>

using namespace ausaxs;

// the handler that replaces libcurl, as pyAUSAXS sets it in the browser. none of these touch the network
namespace {
    std::string read_all(const std::string& path) {
        std::ifstream ifs(path);
        return {std::istreambuf_iterator<char>(ifs), std::istreambuf_iterator<char>()};
    }

    // what the handlers below were called with, and what they write
    std::vector<std::string> urls;
    std::vector<std::string> paths;
    std::string contents = "data_LYS\n";

    bool writing_handler(const char* url, const char* path) {
        urls.emplace_back(url);
        paths.emplace_back(path);
        std::ofstream(path) << contents;
        return true;
    }

    bool failing_handler(const char* url, const char* path) {
        urls.emplace_back(url);
        std::ofstream(path) << "half a file";
        return false;
    }

    bool silent_handler(const char* url, const char*) {
        urls.emplace_back(url);
        return true;
    }

    // serves the CCD definition of glycerol from the test files, as RCSB would
    bool ccd_handler(const char* url, const char* path) {
        urls.emplace_back(url);
        if (std::string(url) != "https://files.rcsb.org/ligands/view/GOL.cif") {return false;}
        std::filesystem::copy_file("tests/files/residues/GOL.cif", path, std::filesystem::copy_options::overwrite_existing);
        return true;
    }

    // restores the default download, and the settings the tests change
    struct Reset {
        Reset() {
            settings::general::verbose = false;
            settings::general::offline = false;
            urls.clear();
            paths.clear();
        }
        ~Reset() {
            net::set_download_handler(nullptr);
            settings::general::offline = false;
        }
    };
}

TEST_CASE("net::download: through a handler") {
    Reset reset;
    test::TempFile file(".cif", "stale");

    SECTION("a successful download replaces the destination") {
        net::set_download_handler(&writing_handler);
        CHECK(net::download("https://example.org/LYS.cif", file));
        REQUIRE(urls.size() == 1);
        CHECK(urls[0] == "https://example.org/LYS.cif");
        CHECK(paths[0] == std::as_const(file).append(".part").path()); // written under a temporary name
        CHECK(read_all(file.path()) == contents);
    }

    SECTION("a failed download keeps the existing file") {
        net::set_download_handler(&failing_handler);
        CHECK_FALSE(net::download("https://example.org/LYS.cif", file));
        CHECK(read_all(file.path()) == "stale");
    }

    SECTION("success without a file counts as a failure") {
        net::set_download_handler(&silent_handler);
        CHECK_FALSE(net::download("https://example.org/LYS.cif", file));
        CHECK(read_all(file.path()) == "stale");
    }

    SECTION("nothing is downloaded in offline mode") {
        net::set_download_handler(&writing_handler);
        settings::general::offline = true;
        CHECK_FALSE(net::download("https://example.org/LYS.cif", file));
        CHECK(urls.empty());
        CHECK(read_all(file.path()) == "stale");
    }

    SECTION("nullptr restores libcurl") {
        net::set_download_handler(&writing_handler);
        net::set_download_handler(nullptr);
        CHECK_FALSE(net::download("http://127.0.0.1:1/LYS.cif", file)); // a refused local port fails at once
        CHECK(urls.empty());
        CHECK(read_all(file.path()) == "stale");
    }
    CHECK_FALSE(std::filesystem::exists(std::as_const(file).append(".part").path()));
}

TEST_CASE("net::download: an unknown residue is downloaded through the handler") {
    Reset reset;
    std::string old_cache = settings::general::cache;
    io::Folder cache("temp/ausaxs_test_cache_" + test::detail::unique_tag());
    settings::general::cache = cache.path();
    net::set_download_handler(&ccd_handler);

    residue::ResidueStorage storage;
    CHECK(storage.load("GOL"));
    CHECK(urls == std::vector<std::string>{"https://files.rcsb.org/ligands/view/GOL.cif"});
    CHECK(storage.get_hydrogens("GOL", "C1", constants::atom_t::C) == 2);
    CHECK(storage.get_hydrogens("GOL", "C2", constants::atom_t::C) == 1);
    CHECK(storage.get_hydrogens("GOL", "O1", constants::atom_t::O) == 1);

    settings::general::cache = old_cache;
    std::filesystem::remove_all(cache.path());
}
