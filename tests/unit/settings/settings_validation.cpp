#include <catch2/catch_test_macros.hpp>

#include <settings/All.h>
#include <settings/SettingsValidation.h>

using namespace ausaxs;

// Pepsi hydration forces 3Å grid cells and radii, with which the grid-derived volume of the Simple and Average models is far too large
TEST_CASE("validate_settings: Pepsi hydration replaces the grid-volume exv models") {
    using ExvMethod = settings::exv::ExvMethod;
    settings::general::verbose = false;
    settings::hydrate::hydration_strategy = settings::hydrate::HydrationStrategy::PepsiStrategy;

    SECTION("Simple and Average are replaced by Pepsi") {
        for (auto method : {ExvMethod::Simple, ExvMethod::Average}) {
            settings::exv::exv_method = method;
            settings::fit::fit_excluded_volume = true;
            settings::validate_settings();
            CHECK(settings::exv::exv_method == ExvMethod::Pepsi);
            CHECK(settings::fit::fit_excluded_volume); // supported by the replacement
        }
    }

    SECTION("models with their own volumes are kept") {
        for (auto method : {ExvMethod::None, ExvMethod::Fraser, ExvMethod::Grid, ExvMethod::Pepsi}) {
            settings::exv::exv_method = method;
            settings::validate_settings();
            CHECK(settings::exv::exv_method == method);
        }
    }

    SECTION("other hydration models leave Simple alone") {
        settings::hydrate::hydration_strategy = settings::hydrate::HydrationStrategy::RadialStrategy;
        settings::exv::exv_method = ExvMethod::Simple;
        settings::validate_settings();
        CHECK(settings::exv::exv_method == ExvMethod::Simple);
    }
}
