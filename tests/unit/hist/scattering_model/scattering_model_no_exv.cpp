#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <data/Body.h>
#include <data/Molecule.h>
#include <dataset/Dataset.h>
#include <form_factor/xray/XrayFormFactor.h>
#include <hist/scattering_model/IScatteringModelExv.h>
#include <settings/All.h>

#include <support/hist_test_helper.h>

#include <cmath>
#include <string>

using namespace ausaxs;

// without a solvent, the excluded volume of any model carries no density, so it must reduce to the vacuum model
TEST_CASE("ScatteringModelNoExv: agrees with an exv model at zero solvent density") {
    settings::general::verbose = false;
    std::string file = GENERATE("2epe", "6lyz", "LAR1-2", "SASDJQ4");
    bool weighted_bins = GENERATE(true, false);
    settings::hist::weighted_bins = weighted_bins; // pinned, since auto resolves differently for the two models
    SECTION(file + (weighted_bins ? " (weighted bins)" : " (unweighted bins)")) {
        data::Molecule protein("tests/files/" + file + ".pdb");

        settings::exv::exv_method = settings::exv::ExvMethod::Vacuum;
        protein.reset_histogram_manager();
        auto I_vacuum = protein.get_histogram()->debye_transform();

        settings::exv::exv_method = settings::exv::ExvMethod::Fraser;
        protein.reset_histogram_manager();
        auto hist = protein.get_histogram();
        auto* exv_model = dynamic_cast<hist::IScatteringModelExv*>(hist.get());
        REQUIRE(exv_model != nullptr);
        exv_model->apply_solvent_density_scaling_factor(0);
        auto I_exv = exv_model->debye_transform();

        REQUIRE(I_vacuum.size() == I_exv.size());
        REQUIRE(compare_hist(I_vacuum.get_intensity(), I_exv.get_intensity(), 0, 1e-9));
    }
}

// beyond the default q axis there are no tabulated form factors, so the intensity is evaluated directly from the distance histogram
TEST_CASE("ScatteringModelNoExv: agrees with the analytical Debye sum beyond the default q axis") {
    settings::general::verbose = false;
    settings::molecule::implicit_hydrogens = false;
    settings::hist::weighted_bins = true;
    settings::exv::exv_method = settings::exv::ExvMethod::Vacuum;

    // two carbons 3 Å apart, and a water 4 and 5 Å from them
    data::Molecule protein({data::Body{
        std::vector<data::AtomFF>{data::AtomFF({0, 0, 0}, form_factor::form_factor_t::C), data::AtomFF({3, 0, 0}, form_factor::form_factor_t::C)},
        std::vector<data::Water>{data::Water({0, 4, 0})}
    }});
    auto hist = protein.get_histogram();

    auto ff_C = form_factor::xray::raw::get(form_factor::form_factor_t::C);
    auto ff_w = form_factor::xray::raw::get(form_factor::form_factor_t::WATER);
    auto sinc = [] (double x) {return std::sin(x)/x;};
    std::vector<double> q = {1.2, 1.5, 2, 3};
    for (double cw : {1.0, 2.0}) {
        hist->apply_water_scaling_factor(cw);
        auto I = hist->debye_transform(q);
        REQUIRE(I.size() == static_cast<int>(q.size()));
        for (int i = 0; i < static_cast<int>(q.size()); ++i) {
            // a water is a group of atoms, so its self-correlation is not the square of its form factor
            double fC = ff_C.evaluate(q[i]), fw = ff_w.evaluate(q[i]);
            double self = 2*ff_C.evaluate_self(q[i]) + cw*cw*ff_w.evaluate_self(q[i]);
            double expected = self + 2*fC*fC*sinc(3*q[i]) + 2*cw*fC*fw*(sinc(4*q[i]) + sinc(5*q[i]));
            INFO("q = " << q[i] << ", cw = " << cw);
            REQUIRE_THAT(I.y(i), Catch::Matchers::WithinRel(expected, 1e-6));
        }
    }
}
