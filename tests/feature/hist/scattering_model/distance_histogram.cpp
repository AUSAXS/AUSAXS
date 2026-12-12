#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <data/Molecule.h>
#include <dataset/Dataset.h>
#include <form_factor/xray/XrayFormFactor.h>
#include <hist/ScatteringProfile.h>
#include <hist/scattering_model/ExactDebyeCalculator.h>
#include <hist/scattering_model/IScatteringModel.h>
#include <hist/scattering_model/ScatteringModelPoint.h>
#include <settings/All.h>

#include <support/hist_test_helper.h>

#include <algorithm>
#include <utility>

using namespace ausaxs;

TEST_CASE("DistanceHistogram: check relative errors") {
    settings::general::verbose = false;
    settings::molecule::implicit_hydrogens = false;
    settings::hist::weighted_bins = true;
    settings::exv::exv_method = settings::exv::ExvMethod::None;
    settings::axes::qmax = constants::axes::q_axis.max;

    // only use small-ish files here
    const auto* file = GENERATE(
        "2epe",
        "6lyz",
        "LAR1-2"
    );

    INFO("Testing file: " << file);
    auto protein = data::Molecule("tests/files/" + std::string(file) + ".pdb");
    protein.clear_hydration();
    auto hist = protein.get_histogram();
    auto I_exact = hist::exact_debye_transform(protein, constants::axes::q_axis.as_vector());

    {   // default q-range
        auto I_estimated = hist->debye_transform();
        REQUIRE(static_cast<int>(I_estimated.size()) == static_cast<int>(I_exact.size()));
        for (int i = 0; i < I_estimated.size(); ++i) {
            auto rel_error = std::abs(I_estimated[i] - I_exact[i]) / I_exact[i];
            REQUIRE(rel_error < 0.02);
        }
    }

    {   // custom q-range: debye_transform(q) must give the same result as debye_transform()
        auto q_vec = constants::axes::q_axis.as_vector();
        auto I_default = hist->debye_transform();
        auto I_custom  = hist->debye_transform(q_vec);
        REQUIRE(I_custom.size() == I_default.size());
        for (int i = 0; i < I_custom.size(); ++i) {
            REQUIRE_THAT(I_custom.y(i), Catch::Matchers::WithinRelMatcher(I_default[i], 1e-6));
        }
    }
}

TEST_CASE("DistanceHistogram: crystals with fine binning") {
    settings::general::verbose = false;
    settings::molecule::implicit_hydrogens = false;
    settings::hist::weighted_bins = true;
    settings::exv::exv_method = settings::exv::ExvMethod::None;
    settings::axes::qmax = constants::axes::q_axis.max;
    settings::axes::bin_width = 0.05;

    const auto* file = GENERATE(
        "c60",
        "diamond"
    );

    auto protein = data::Molecule("tests/files/" + std::string(file) + ".pdb");
    protein.clear_hydration();
    auto hist = protein.get_histogram();
    auto I_exact = hist::exact_debye_transform(protein, constants::axes::q_axis.as_vector());

    auto I_estimated = hist->debye_transform();
    REQUIRE(static_cast<int>(I_estimated.size()) == static_cast<int>(I_exact.size()));
    double I0 = I_exact[0]; // forward scattering as normalization
    for (int i = 0; i < I_estimated.size(); ++i) {
        auto abs_err = std::abs(I_estimated[i] - I_exact[i]) / I0;
        REQUIRE(abs_err < 0.01);
    }
}

TEST_CASE("Wide-angle scattering: gold nanoparticles") {
    settings::general::input_q_unit = settings::general::QUnit::USER_A;
    settings::axes::clamp_to_qrange = false;
    settings::axes::bin_width = 0.1;

    // expected scattering
    Dataset expected("tests/files/carbon_sphere_waxs.dat");

    // calculate scattering from the molecule
    data::Molecule mol("tests/files/carbon_sphere.xyz");
    mol.clear_hydration();

    auto normalise = [] (std::vector<double> y) {
        double s = y.front();
        std::ranges::transform(y, y.begin(), [s] (double v) {return v/s;});
        return y;
    };

    SECTION("point model") {
        settings::exv::exv_method = settings::exv::ExvMethod::None;
        auto I = hist::ScatteringModelPoint(std::move(*mol.get_total_histogram())).debye_transform(expected.x());
        REQUIRE(compare_hist_approx(normalise(I.y()), normalise(expected.y()), 1e-6, 0.01));
    }

    // TODO: a placeholder until the exv models can be evaluated at arbitrary q, at which point they can be compared with the vacuum model there.
    // every atom is a carbon, so the form factor is an overall factor f_C(q)^2 which is divided out
    SECTION("vacuum model") {
        REQUIRE(std::ranges::all_of(mol.get_atoms(), [] (const data::AtomFF& a) {return a.form_factor_type() == form_factor::form_factor_t::C;}));
        settings::exv::exv_method = settings::exv::ExvMethod::Vacuum;
        mol.reset_histogram_manager();
        auto I = mol.get_histogram()->debye_transform(expected.x());
        auto ff = form_factor::xray::raw::get(form_factor::form_factor_t::C);
        std::ranges::transform(I.y(), I.x(), I.y().begin(), [&ff] (double Iq, double q) {return Iq/ff.evaluate_self(q);});
        REQUIRE(compare_hist_approx(normalise(I.y()), normalise(expected.y()), 1e-6, 0.01));
    }
}

