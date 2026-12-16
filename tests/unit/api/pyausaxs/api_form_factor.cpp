#include <api/api_pyausaxs.h>
#include <settings/All.h>

#include <catch2/catch_test_macros.hpp>

#include <map>
#include <string>

using namespace ausaxs;

TEST_CASE("ff_get_current_exv_volumes") {
    settings::general::verbose = false;
    settings::general::keep_hydrogens = false;
    settings::exv::exv_set = settings::exv::ExvSet::MinimumFluctutation_implicit_H;

    auto get_volumes = [] () {
        const char** types;
        double* volumes;
        int n, status = 1;
        ff_get_current_exv_volumes(&types, &volumes, &n, &status);
        REQUIRE(status == 0);
        std::map<std::string, double> result;
        for (int i = 0; i < n; ++i) {result[types[i]] = volumes[i];}
        return result;
    };

    auto implicit = get_volumes();
    CHECK(implicit.contains("OTH"));
    CHECK_FALSE(implicit.contains("HOH"));
    for (const auto& [type, volume] : implicit) {
        double expected;
        int status = 1;
        ff_get_current_exv_volume(type.c_str(), &expected, &status);
        REQUIRE(status == 0);
        CHECK(volume == expected);
    }

    settings::exv::exv_set = settings::exv::ExvSet::Voronoi_implicit_H;
    CHECK(get_volumes().at("CH2") != implicit.at("CH2"));
}
