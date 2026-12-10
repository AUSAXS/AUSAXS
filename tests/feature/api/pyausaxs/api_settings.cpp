#include <api/api_helper.h>
#include <api/ObjectStorage.h>
#include <api/pyausaxs/api_settings.h>
#include <form_factor/neutron/NeutronSolvent.h>
#include <settings/ScatteringSettings.h>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <string>

using namespace ausaxs;

TEST_CASE("set_setting: neutron_d2o_fraction sets the neutron solvent density") {
    int status = 1;
    set_setting("neutron_d2o_fraction", "0.42", &status);
    REQUIRE(status == 0);
    double density = settings::scattering::neutron::solvent_density;
    CHECK_THAT(density, Catch::Matchers::WithinAbs(form_factor::neutron::solvent_density(0.42), 1e-12));
}

TEST_CASE("get_setting: neutron_d2o_fraction reads the neutron solvent density") {
    settings::scattering::neutron::solvent_density = form_factor::neutron::solvent_density(0.42);

    int status = 1;
    const char* value = nullptr;
    const char* type = nullptr;
    int id = get_setting("neutron_d2o_fraction", &value, &type, &status);
    REQUIRE(status == 0);
    CHECK_THAT(std::stod(value), Catch::Matchers::WithinAbs(0.42, 1e-12));
    CHECK(std::string(type) == "double");
    api::ObjectStorage::deregister_object(id);
}
