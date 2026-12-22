#include <algorithm>
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <constants/ConstantsAxes.h>
#include <data/Molecule.h>
#include <form_factor/lookup/FormFactorManager.h>
#include <form_factor/xray/XrayFormFactor.h>
#include <hist/histogram_manager/HistogramManager.h>
#include <hist/histogram_manager/HistogramManagerMT.h>
#include <hist/histogram_manager/HistogramManagerMTFFAvg.h>
#include <hist/histogram_manager/HistogramManagerMTFFExplicit.h>
#include <hist/histogram_manager/HistogramManagerMTFFGrid.h>
#include <hist/histogram_manager/PartialHistogramManager.h>
#include <hist/histogram_manager/PartialHistogramManagerMT.h>
#include <hist/scattering_model/IScatteringModel.h>
#include <settings/All.h>

#include <support/hist_test_helper.h>

using namespace ausaxs;
using namespace ausaxs::data;

// calculate the exact aa profile assuming all atoms are carbon
static auto exact_aa_carbon = [] (const data::Molecule& molecule) {
    container::Container2D<double> distances(
        static_cast<int>(molecule.get_atoms().size()), static_cast<int>(molecule.get_atoms().size())
    );
    auto atoms = molecule.get_atoms();
    for (int i = 0; i < static_cast<int>(atoms.size()); ++i) {
        for (int j = 0; j < static_cast<int>(atoms.size()); ++j) {
            distances(i, j) = atoms[i].coordinates().distance(atoms[j].coordinates());
        }
    }

    auto qaxis = constants::axes::q_axis.sub_axis_covering(settings::axes::qmin, settings::axes::qmax);
    auto q0 = constants::axes::q_axis.get_bin(settings::axes::qmin);
    hist::ScatteringProfile I(std::vector<double>(qaxis.bins, 0), qaxis);
    for (int q = q0; q < q0+qaxis.bins; ++q) {
        double sum = 0;
        for (int i = 0; i < static_cast<int>(atoms.size()); ++i) {
            for (int j = 0; j < static_cast<int>(atoms.size()); ++j) {
                double qd = constants::axes::q_vals[q]*distances(i, j);
                if (qd < 1e-6) {
                    sum += 1;
                } else {
                    sum += std::sin(qd)/(qd);
                }
            }
        }
        I[q-q0] = sum;
    }
    return I;
};

TEST_CASE("ScatteringModelSimple::debye_transform: every manager agrees with the exact sum") {
    settings::exv::exv_method = settings::exv::ExvMethod::None; // the expected histograms use the unmodified atomic weights
    settings::general::warnings = true;
    settings::general::verbose = false;
    settings::molecule::implicit_hydrogens = false;

    SECTION("analytical") {
        const auto* data = GENERATE(
            "2epe",
            "6lyz",
            "c60",
            "diamond",
            "LAR1-2"
        );

        SECTION("real data (" + std::string(data) + ")") {
            data::Molecule protein("tests/files/" + std::string(data) + ".pdb");
            protein.clear_hydration();
            for (auto& atom : protein.iterate_atoms()) {
                atom.form_factor_type() = form_factor::form_factor_t::C;
                atom.weight() = 1;
            }

            auto exact = exact_aa_carbon(protein);
            auto ff = form_factor::xray::raw::get(form_factor::form_factor_t::C);
            { // hm
                auto hm = hist::HistogramManager<true>(&protein).calculate_all()->get_profile_aa();
                auto axis = hm.get_axis().as_vector();
                auto counts = hm.get_intensity();
                std::ranges::transform(counts, axis, counts.begin(), [] (double x, double q) {return x*std::exp(q*q);});
                REQUIRE(compare_hist(exact, counts, 0, 1e-2)); // 1% error allowed
            }
            { // hm_mt
                auto hm_mt = hist::HistogramManagerMT<true>(&protein).calculate_all()->get_profile_aa();
                auto axis = hm_mt.get_axis().as_vector();
                auto counts = hm_mt.get_intensity();
                std::ranges::transform(counts, axis, counts.begin(), [] (double x, double q) {return x*std::exp(q*q);});
                REQUIRE(compare_hist(exact, counts, 0, 1e-2));
            }
            form_factor::manager::use_form_factors(protein); // the form factor managers below are constructed directly, bypassing the factory which normally selects these
            { // hm_mt_ff_avg
                auto hm_mt_ff_avg = hist::HistogramManagerMTFFAvg<true>(&protein).calculate_all()->get_profile_aa();
                auto axis = hm_mt_ff_avg.get_axis().as_vector();
                auto counts = hm_mt_ff_avg.get_intensity();
                std::ranges::transform(counts, axis, counts.begin(), 
                    [ff] (double x, double q) {return x/std::pow(ff.evaluate(q), 2);}
                );
                REQUIRE(compare_hist(exact, counts, 0, 1e-2));
            }
            { // hm_mt_ff_explicit
                auto hm_mt_ff_explicit = hist::HistogramManagerMTFFExplicit<true>(&protein).calculate_all()->get_profile_aa();
                auto axis = hm_mt_ff_explicit.get_axis().as_vector();
                auto counts = hm_mt_ff_explicit.get_intensity();
                std::ranges::transform(counts, axis, counts.begin(), 
                    [ff] (double x, double q) {return x/std::pow(ff.evaluate(q), 2);}
                );
                REQUIRE(compare_hist(exact, counts, 0, 1e-2));
            }
            { // hm_mt_ff_grid
                auto hm_mt_ff_grid = hist::HistogramManagerMTFFGrid(&protein).calculate_all()->get_profile_aa();
                auto axis = hm_mt_ff_grid.get_axis().as_vector();
                auto counts = hm_mt_ff_grid.get_intensity();
                std::ranges::transform(counts, axis, counts.begin(), 
                    [ff] (double x, double q) {return x/std::pow(ff.evaluate(q), 2);}
                );
                REQUIRE(compare_hist(exact, counts, 0, 1e-2));
            }
            { // phm
                auto phm = hist::PartialHistogramManager<true>(&protein).calculate_all()->get_profile_aa();
                auto axis = phm.get_axis().as_vector();
                auto counts = phm.get_intensity();
                std::ranges::transform(counts, axis, counts.begin(), [] (double x, double q) {return x*std::exp(q*q);});
                REQUIRE(compare_hist(exact, counts, 0, 1e-2));
            }
            { // phm_mt
                settings::general::threads = 1;
                auto phm_mt = hist::PartialHistogramManagerMT<true>(&protein).calculate_all()->get_profile_aa();
                auto axis = phm_mt.get_axis().as_vector();
                auto counts = phm_mt.get_intensity();
                std::ranges::transform(counts, axis, counts.begin(), [] (double x, double q) {return x*std::exp(q*q);});
                REQUIRE(compare_hist(exact, counts, 0, 1e-2));
            }
        }
    }
}

TEST_CASE("ScatteringModelSimple: partial and plain managers agree on I(0)") {
    settings::general::verbose = false;
    settings::molecule::implicit_hydrogens = false;
    auto I0 = [] (bool partial) {
        settings::internal_state::prefer_partial_manager = partial;
        data::Molecule protein("tests/files/3sba.pdb"); // its few Zn and Cl atoms share the OTHER slot
        protein.clear_hydration();
        return protein.get_histogram()->debye_transform().get_intensity().front();
    };
    REQUIRE_THAT(I0(true), Catch::Matchers::WithinRel(I0(false), 1e-6));
}
