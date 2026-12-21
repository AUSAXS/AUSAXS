#include <api/api_pyausaxs.h>
#include <data/Molecule.h>
#include <em/ImageStack.h>
#include <settings/All.h>

#include <catch2/catch_test_macros.hpp>

#include <string>

using namespace ausaxs;

TEST_CASE("em_map_save_model") {
    settings::em::hydrate = false;
    settings::general::verbose = false;
    std::string path = "temp/tests/api/em_map_save_model/model.pdb";

    int status = 1;
    int map = em_map_read("tests/files/test.ccp4", &status);
    REQUIRE(status == 0);
    em_map_save_model(map, 0.5, path.c_str(), &status);
    REQUIRE(status == 0);

    em::ImageStack images("tests/files/test.ccp4");
    CHECK(data::Molecule(path).size_atom() == images.count_voxels(images.from_level(0.5)));
}

TEST_CASE("em_map_mass") {
    settings::em::hydrate = false;
    settings::general::verbose = false;

    int status = 1;
    int map = em_map_read("tests/files/test.ccp4", &status);
    REQUIRE(status == 0);

    double low, high;
    em_map_mass(map, 0.1, &low, &status);
    REQUIRE(status == 0);
    em_map_mass(map, 1, &high, &status);
    REQUIRE(status == 0);
    CHECK(0 < high);
    CHECK(high < low);
}
