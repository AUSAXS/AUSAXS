#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <data/Body.h>
#include <data/Molecule.h>
#include <dataset/Dataset.h>  // IWYU pragma: keep
#include <form_factor/xray/XrayFormFactor.h>
#include <hist/scattering_model/ScatteringModelExvBase.h>
#include <settings/All.h>

#include <cmath>
#include <numeric>

using namespace ausaxs;
using namespace ausaxs::data;

namespace {
    // three carbons and two waters whose ten distances are at least three bins apart, so with weighted bins every pair sits alone in a bin
    // at its exact distance
    Molecule make_molecule() {
        std::vector<AtomFF> atoms = {
            AtomFF({0, 0, 0}, form_factor::form_factor_t::C),
            AtomFF({3, 0, 0}, form_factor::form_factor_t::C),
            AtomFF({0, 6, 0}, form_factor::form_factor_t::C)
        };
        std::vector<Water> waters = {Water({3, -3, 3}), Water({4, 0, -8})};
        return Molecule({Body{atoms, waters}});
    }

    int bin_of(const std::vector<double>& d_axis, double r) {
        for (int i = 0; i < static_cast<int>(d_axis.size()); ++i) {
            if (std::abs(d_axis[i] - r) < 1e-3) {return i;}
        }
        FAIL("no bin at distance " << r);
        return -1;
    }

    void setup() {
        settings::general::verbose = false;
        settings::molecule::implicit_hydrogens = false;
        settings::hist::weighted_bins = true;
        settings::exv::exv_method = settings::exv::ExvMethod::Fraser;
    }
}

TEST_CASE("ScatteringModelExvBase: partial distance counts") {
    setup();
    auto molecule = make_molecule();
    auto hist = molecule.get_histogram();
    auto* model = dynamic_cast<hist::ScatteringModelExvBase*>(hist.get());
    REQUIRE(model != nullptr);
    const auto& d = model->get_d_axis();
    double cc = 3, cc2 = 6, cc3 = std::sqrt(45);
    double cw1 = std::sqrt(27), cw2 = std::sqrt(80), cw3 = std::sqrt(18), cw4 = std::sqrt(65), cw5 = std::sqrt(99), cw6 = std::sqrt(116);
    double ww = std::sqrt(131);

    SECTION("atom-atom pairs are counted in both orders, with the self-correlations at zero distance") {
        const auto& aa = model->get_aa_counts();
        CHECK(aa.index(0) == 3);
        CHECK(aa.index(bin_of(d, cc)) == 2);
        CHECK(aa.index(bin_of(d, cc2)) == 2);
        CHECK(aa.index(bin_of(d, cc3)) == 2);
        CHECK_THAT(std::accumulate(aa.begin(), aa.end(), 0.0), Catch::Matchers::WithinAbs(9, 1e-9));
    }

    SECTION("atom-water pairs are counted once") {
        const auto& aw = model->get_aw_counts();
        for (double r : {cw1, cw2, cw3, cw4, cw5, cw6}) {
            CHECK(aw.index(bin_of(d, r)) == 1);
        }
        CHECK_THAT(std::accumulate(aw.begin(), aw.end(), 0.0), Catch::Matchers::WithinAbs(6, 1e-9));
    }

    SECTION("water-water pairs are counted like the atoms") {
        const auto& w = model->get_ww_counts();
        CHECK(w.index(0) == 2);
        CHECK(w.index(bin_of(d, ww)) == 2);
        CHECK_THAT(std::accumulate(w.begin(), w.end(), 0.0), Catch::Matchers::WithinAbs(4, 1e-9));
    }

    // every ordered pair of scatterers counts once, a water with the weight of the hydration scaling
    SECTION("total counts follow the hydration scaling") {
        double k = 2.5;
        model->apply_water_scaling_factor(k);
        const auto& total = model->get_total_raw_counts();
        CHECK_THAT(total[0], Catch::Matchers::WithinAbs(3 + 2*k*k, 1e-9));
        CHECK_THAT(total[bin_of(d, cc)], Catch::Matchers::WithinAbs(2, 1e-9));
        CHECK_THAT(total[bin_of(d, cw1)], Catch::Matchers::WithinAbs(2*k, 1e-9));
        CHECK_THAT(total[bin_of(d, ww)], Catch::Matchers::WithinAbs(2*k*k, 1e-9));
        CHECK_THAT(std::accumulate(total.begin(), total.end(), 0.0), Catch::Matchers::WithinAbs(std::pow(3 + 2*k, 2), 1e-9));
    }

    // the weighted counts are the pair distribution p(r): each ordered pair weighted by the product of the forward scattering of the two
    SECTION("weighted counts are the pair distribution") {
        double k = 2.5;
        model->apply_water_scaling_factor(k);
        double fC = form_factor::xray::raw::get(form_factor::form_factor_t::C).evaluate(0);
        double fw = form_factor::xray::raw::get(form_factor::form_factor_t::WATER).evaluate(0);
        const auto& p = model->get_weighted_counts();
        CHECK_THAT(p[0], Catch::Matchers::WithinRel(3*fC*fC + 2*k*k*fw*fw, 1e-3));
        CHECK_THAT(p[bin_of(d, cc2)], Catch::Matchers::WithinRel(2*fC*fC, 1e-3));
        CHECK_THAT(p[bin_of(d, cw5)], Catch::Matchers::WithinRel(2*k*fC*fw, 1e-3));
        CHECK_THAT(p[bin_of(d, ww)], Catch::Matchers::WithinRel(2*k*k*fw*fw, 1e-3));
        CHECK_THAT(std::accumulate(p.begin(), p.end(), 0.0), Catch::Matchers::WithinRel(std::pow(3*fC + 2*k*fw, 2), 1e-3));
    }
}

// the excluded volume form factors are only tabulated on the default q axis
TEST_CASE("ScatteringModelExvBase: q beyond the default axis is refused") {
    setup();
    auto molecule = make_molecule();
    auto hist = molecule.get_histogram();
    REQUIRE_NOTHROW(hist->debye_transform(std::vector<double>{0.1, 0.5, 0.9}));
    REQUIRE_THROWS(hist->debye_transform(std::vector<double>{0.5, 1.5, 2}));
}
