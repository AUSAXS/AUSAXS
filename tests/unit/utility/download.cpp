#include <catch2/catch_test_macros.hpp>

#include <settings/GeneralSettings.h>
#include <utility/Download.h>

#include <support/temp_file.h>

#include <filesystem>
#include <fstream>
#include <iterator>
#include <string>
#include <vector>

using namespace ausaxs;

namespace {
    std::string read_all(const std::string& path) {
        std::ifstream ifs(path);
        return {std::istreambuf_iterator<char>(ifs), std::istreambuf_iterator<char>()};
    }

    // the temporary name the download is written under
    std::string partial(const io::File& file) {
        return file.append(".part").path();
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
}

TEST_CASE("net::download: through a handler") {
    settings::general::verbose = false;
    settings::general::offline = false;
    urls.clear();
    paths.clear();
    test::TempFile file(".cif");
    file.remove();

    SECTION("a successful download writes the destination") {
        net::set_download_handler(&writing_handler);
        CHECK(net::download("https://example.org/LYS.cif", file));
        REQUIRE(urls.size() == 1);
        CHECK(urls[0] == "https://example.org/LYS.cif");
        CHECK(paths[0] == partial(file)); // written under a temporary name
        CHECK(read_all(file.path()) == contents);
    }

    SECTION("a failed download leaves no file behind") {
        net::set_download_handler(&failing_handler);
        CHECK_FALSE(net::download("https://example.org/LYS.cif", file));
        CHECK_FALSE(file.exists());
    }

    SECTION("nothing is downloaded in offline mode") {
        net::set_download_handler(&writing_handler);
        settings::general::offline = true;
        CHECK_FALSE(net::download("https://example.org/LYS.cif", file));
        CHECK(urls.empty());
        CHECK_FALSE(file.exists());
    }

    SECTION("nullptr restores libcurl") {
        net::set_download_handler(&writing_handler);
        net::set_download_handler(nullptr);
        CHECK_FALSE(net::download("http://127.0.0.1:1/LYS.cif", file)); // a refused local port fails at once
        CHECK(urls.empty());
        CHECK_FALSE(file.exists());
    }
    CHECK_FALSE(std::filesystem::exists(partial(file)));
}
