#include <api/api_pyausaxs.h>
#include <settings/All.h>

#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <filesystem>
#include <string>

using namespace ausaxs;

TEST_CASE("em_map_fit") {
    settings::general::verbose = false;
    settings::em::sample_frequency = 3;
    settings::fit::max_iterations = 20;
    std::string output = "temp/tests/api/em_map_fit/";
    settings::general::output = output;
    std::filesystem::remove_all(output);

    int status = 1;
    int map = em_map_read("tests/files/emd_24889.map", &status);
    REQUIRE(status == 0);
    int data = data_read("tests/files/SASDJG5.dat", &status);
    REQUIRE(status == 0);
    int fit = em_map_fit(map, data, 6, 10, &status);
    REQUIRE(status == 0);
    CHECK_FALSE(std::filesystem::exists(output));

    double level, mass;
    em_fit_get_info(fit, &level, &mass, &status);
    REQUIRE(status == 0);
    CHECK((6 < level && level < 10));
    CHECK(0 < mass);

    const char** pars;
    double *pvals, *perr_min, *perr_max;
    int n_pars, dof;
    double chi2;
    fit_get_fit_info(fit, &pars, &pvals, &perr_min, &perr_max, &n_pars, &chi2, &dof, &status);
    REQUIRE(status == 0);
    CHECK(0 < dof);

    for (auto get_landscape : {em_fit_get_landscape, em_fit_get_smoothed_landscape, em_fit_get_minima, em_fit_get_near_minimum}) {
        double *levels, *chi2r, *masses;
        int n;
        get_landscape(fit, &levels, &chi2r, &masses, &n, &status);
        REQUIRE(status == 0);
        REQUIRE(0 < n);
        CHECK(std::is_sorted(levels, levels+n));
        CHECK(std::all_of(levels, levels+n, [] (double l) {return 6 <= l && l <= 10;}));
        CHECK(std::all_of(chi2r, chi2r+n, [] (double c) {return 0 < c;}));
        CHECK(std::all_of(masses, masses+n, [] (double m) {return 0 < m;}));
    }
}
