#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <data/Molecule.h>
#include <dataset/Dataset.h>
#include <hist/ScatteringProfile.h>
#include <hist/scattering_model/ExactDebyeCalculator.h>
#include <hist/scattering_model/IScatteringModel.h>
#include <settings/All.h>

#include <cmath>

using namespace ausaxs;

TEST_CASE("DistanceHistogram: extended q-range") {
    settings::general::verbose = false;
    settings::molecule::implicit_hydrogens = false;
    settings::hist::weighted_bins = true;
    settings::exv::exv_method = settings::exv::ExvMethod::None;

    auto protein = data::Molecule("tests/files/2epe.pdb");
    protein.clear_hydration();
    auto hist = protein.get_histogram();

    std::vector<double> q(200);
    for (int i = 0; i < static_cast<int>(q.size()); ++i) {
        q[i] = (i+1)*(10./static_cast<double>(q.size())); // q values from 0.05 to 10 Å⁻¹
    }
    auto I_dynamic = hist->debye_transform(q);
    auto I_exact   = hist::exact_debye_transform(protein, q);

    REQUIRE(static_cast<int>(I_dynamic.size()) == static_cast<int>(q.size()));
    for (int i = 0; i < I_dynamic.size(); ++i) {
        auto rel_error = std::abs(I_dynamic.y(i) - I_exact[i]) / I_exact[i];
        REQUIRE(rel_error < 0.03);
    }
}

// a custom q range leaving qmin..qmax must still be evaluated with the full model: its form factors and excluded volume
TEST_CASE("DistanceHistogram: custom q outside qmin..qmax keeps the model") {
    settings::general::verbose = false;
    settings::internal_state::allow_decorrelate_atom_order = false;
    settings::molecule::implicit_hydrogens = false;
    settings::hist::weighted_bins = true;
    auto exv = GENERATE(
        settings::exv::ExvMethod::None, settings::exv::ExvMethod::Simple, settings::exv::ExvMethod::Average,
        settings::exv::ExvMethod::Fraser, settings::exv::ExvMethod::Grid, settings::exv::ExvMethod::FoXS
    );
    settings::exv::exv_method = exv;

    auto protein = data::Molecule("tests/files/2epe.pdb");
    protein.clear_hydration();

    // reference: the model's own profile over the whole default q axis
    settings::axes::qmin = constants::axes::q_axis.min;
    settings::axes::qmax = constants::axes::q_axis.max;
    auto reference = protein.get_histogram()->debye_transform().as_dataset();

    settings::axes::qmax = 0.5;
    auto hist = protein.get_histogram();
    std::vector<double> q_inside = {0.01, 0.1, 0.3, 0.45};
    std::vector<double> q = {constants::axes::q_axis.min, 0.05, 0.2, 0.45, 0.6, 0.8, 0.95, 1.0};
    auto I_inside = hist->debye_transform(q_inside);
    auto I = hist->debye_transform(q);
    auto I_inside_after = hist->debye_transform(q_inside);
    auto I_ref = reference.interpolate(q);

    for (unsigned int i = 0; i < q.size(); ++i) {
        CHECK_THAT(I.y(i), Catch::Matchers::WithinRel(I_ref.y(i), 1e-6));
    }
    for (unsigned int i = 0; i < q_inside.size(); ++i) {
        CHECK_THAT(I_inside_after.y(i), Catch::Matchers::WithinRel(I_inside.y(i), 1e-6));
    }
}
