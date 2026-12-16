#include <api/api_pyausaxs.h>
#include <settings/All.h>

#include <catch2/catch_test_macros.hpp>

#include <iostream>
#include <sstream>
#include <string>

using namespace ausaxs;

TEST_CASE("ff_get_current_exv_volume") {
    settings::general::verbose = false;
    settings::exv::exv_set = settings::exv::ExvSet::MinimumFluctutation_implicit_H;
    double volume = -1;
    int status = -1;

    SECTION("present") {
        ff_get_current_exv_volume("CH2", &volume, &status);
        CHECK(status == 0);
        CHECK(volume > 0);
    }

    SECTION("a missing volume is reported without printing") {
        std::ostringstream printed;
        auto* cout = std::cout.rdbuf(printed.rdbuf());
        auto* cerr = std::cerr.rdbuf(printed.rdbuf());
        ff_get_current_exv_volume("HOH", &volume, &status);
        std::cout.rdbuf(cout);
        std::cerr.rdbuf(cerr);
        CHECK(status == 1);
        CHECK(volume == -1);
        CHECK(printed.str().empty());

        char* msg = nullptr;
        int msg_status = 1;
        get_last_error_msg(&msg, &msg_status);
        REQUIRE(msg_status == 0);
        CHECK(std::string(msg).find("no volume for \"HOH\"") != std::string::npos);
    }
}
