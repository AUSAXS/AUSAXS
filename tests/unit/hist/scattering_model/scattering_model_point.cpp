#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <data/Body.h>
#include <data/Molecule.h>
#include <dataset/Dataset.h>
#include <hist/scattering_model/ScatteringModelPoint.h>
#include <settings/All.h>

#include <cmath>

using namespace ausaxs;
using namespace ausaxs::data;

// three point scatterers of weights 1, 2 and 3 at mutual distances 3, 4 and 5 Å: with weighted bins each distance is binned exactly, so
// the intensity is the analytical Debye sum without any form factor
TEST_CASE("ScatteringModelPoint::debye_transform: agrees with the analytical Debye sum") {
    settings::general::verbose = false;
    settings::molecule::implicit_hydrogens = false;
    settings::hist::weighted_bins = true;
    settings::exv::exv_method = settings::exv::ExvMethod::None;

    Molecule molecule({Body(std::vector<AtomFF>{
        AtomFF({0, 0, 0}, form_factor::form_factor_t::C, 1),
        AtomFF({3, 0, 0}, form_factor::form_factor_t::C, 2),
        AtomFF({0, 4, 0}, form_factor::form_factor_t::C, 3)
    })});
    hist::ScatteringModelPoint model(std::move(*molecule.get_total_histogram()));

    auto sinc = [] (double x) {return x == 0 ? 1 : std::sin(x)/x;};
    auto expected = [&] (double q) {return 1 + 4 + 9 + 2*(1*2*sinc(3*q) + 1*3*sinc(4*q) + 2*3*sinc(5*q));};

    SECTION("on the default q axis") {
        auto I = model.debye_transform();
        auto q = I.get_axis().as_vector();
        for (int i = 0; i < I.size(); ++i) {
            INFO("q = " << q[i]);
            REQUIRE_THAT(I[i], Catch::Matchers::WithinRel(expected(q[i]), 1e-6));
        }
    }

    SECTION("beyond the default q axis") {
        std::vector<double> q = {1.5, 2, 5, 10};
        auto I = model.debye_transform(q);
        REQUIRE(I.size() == static_cast<int>(q.size()));
        for (int i = 0; i < static_cast<int>(q.size()); ++i) {
            INFO("q = " << q[i]);
            REQUIRE_THAT(I.y(i), Catch::Matchers::WithinRel(expected(q[i]), 1e-6));
        }
    }
}
