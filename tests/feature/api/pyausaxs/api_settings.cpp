#include <api/pyausaxs/api_settings.h>
#include <form_factor/neutron/NeutronSolvent.h>
#include <settings/ScatteringSettings.h>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

using namespace ausaxs;

TEST_CASE("set_neutron_d2o_fraction: sets the neutron solvent density") {
    int status = 1;
    set_neutron_d2o_fraction(0.42, &status);
    REQUIRE(status == 0);
    double density = settings::scattering::neutron::solvent_density;
    CHECK_THAT(density, Catch::Matchers::WithinAbs(form_factor::neutron::solvent_density(0.42), 1e-12));

    double d2o_fraction = 0;
    get_neutron_d2o_fraction(&d2o_fraction, &status);
    REQUIRE(status == 0);
    CHECK_THAT(d2o_fraction, Catch::Matchers::WithinAbs(0.42, 1e-12));
}

TEST_CASE("set_neutron_d2o_fraction: a fraction outside [0, 1] is refused") {
    int status = 0;
    set_neutron_d2o_fraction(1.5, &status);
    CHECK(status != 0);
}
