#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <constants/ConstantsAxes.h>
#include <data/Body.h>
#include <data/Molecule.h>
#include <data/state/Signaller.h>  // IWYU pragma: keep
#include <data/state/StateManager.h>
#include <data/symmetry/CyclicSymmetry.h>
#include <form_factor/FormFactorType.h>
#include <form_factor/lookup/FormFactorManager.h>
#include <hist/histogram_manager/HistogramManagerMTFFAvg.h>
#include <hist/histogram_manager/HistogramManagerMTFFExplicit.h>
#include <hist/histogram_manager/HistogramManagerMTFFGrid.h>
#include <hist/histogram_manager/PartialHistogramManager.h>
#include <hist/histogram_manager/PartialHistogramManagerMT.h>
#include <hist/histogram_manager/PartialSymmetryManagerMT.h>
#include <hist/histogram_manager/SymmetryManagerMT.h>
#include <hist/scattering_model/ExactDebyeCalculator.h>
#include <hist/scattering_model/IScatteringModel.h>
#include <hist/scattering_model/ScatteringModelExvBase.h>
#include <settings/All.h>
#include <utility/Random.h>

#include <support/hist_test_helper.h>

#include <algorithm>
#include <memory>

using namespace ausaxs;
using namespace ausaxs::data;
using ff_t = form_factor::form_factor_t;

struct analytical_histogram {
    // calculation: 8 identical points. 
    //      each point has:
    //          1 line  of length 0
    //          3 lines of length 2
    //          3 lines of length sqrt(2*2^2) = sqrt(8) = 2.82
    //          1 line  of length sqrt(3*2^2) = sqrt(12) = 3.46
    static std::vector<double> calc_exp() {
        auto width = constants::axes::d_axis.width();
        std::vector<double> res(static_cast<std::size_t>(std::round(3.5/width)+1));
        res[0] = 8;
        res[static_cast<std::size_t>(std::round(2/width))] += 8*3;
        res[static_cast<std::size_t>(std::round(std::sqrt(8)/width))] += 8*3;
        res[static_cast<std::size_t>(std::round(std::sqrt(12)/width))] += 8*1;
        return res;
    }

    std::vector<double> p_exp = calc_exp();
};

template<typename MANAGER>
static void run_test1(const Molecule& protein, const auto& target) {
    form_factor::manager::use_form_factors(protein); // the manager is constructed directly, bypassing the factory which normally selects these
    auto h = MANAGER(&protein).calculate_all();
    REQUIRE(compare_hist(get_raw_counts(h.get()), target));
}

template<template<bool> class MANAGER>
static void run_test1(const Molecule& protein, const auto& target) {
    form_factor::manager::use_form_factors(protein); // the manager is constructed directly, bypassing the factory which normally selects these
    auto h1 = MANAGER<false>(&protein).calculate_all();
    REQUIRE(compare_hist(get_raw_counts(h1.get()), target));

    auto h2 = MANAGER<true>(&protein).calculate_all();
    REQUIRE(compare_hist(get_raw_counts(h2.get()), target));
}

TEST_CASE_METHOD(analytical_histogram, "HistogramManager::calculate_all", "[gpu]") {
    settings::exv::exv_method = settings::exv::ExvMethod::None; // the expected histograms use the unmodified atomic weights
    settings::molecule::implicit_hydrogens = false;
    settings::general::verbose = false;

    SECTION("analytical") {
        SECTION("atoms only") {
            // the following just describes the eight corners of a cube centered at origo
            std::vector<AtomFF> b1 = {AtomFF({-1, -1, -1}, form_factor::form_factor_t::C), AtomFF({-1, 1, -1}, form_factor::form_factor_t::C)};
            std::vector<AtomFF> b2 = {AtomFF({ 1, -1, -1}, form_factor::form_factor_t::C), AtomFF({ 1, 1, -1}, form_factor::form_factor_t::C)};
            std::vector<AtomFF> b3 = {AtomFF({-1, -1,  1}, form_factor::form_factor_t::C), AtomFF({-1, 1,  1}, form_factor::form_factor_t::C)};
            std::vector<AtomFF> b4 = {AtomFF({ 1, -1,  1}, form_factor::form_factor_t::C), AtomFF({ 1, 1,  1}, form_factor::form_factor_t::C)};
            std::vector<Body> a = {Body(b1), Body(b2), Body(b3), Body(b4)};
            Molecule protein(a);
            protein.set_histogram_manager(settings::hist::HistogramManagerChoice::HistogramManager);
            set_unity_charge(protein);

            invoke_for_all_histogram_manager_variants(
                []<typename MANAGER>(const Molecule& protein, const auto& target) {
                    run_test1<MANAGER>(protein, target);
                },
                []<template<bool> class MANAGER>(const Molecule& protein, const auto& target) {
                    run_test1<MANAGER>(protein, target);
                },
                protein, p_exp
            );
        }

        SECTION("waters only") {
            // the following just describes the eight corners of a cube centered at origo, with an additional atom at the very middle
            std::vector<AtomFF> a = {};
            std::vector<Water> w = {
                Water({-1, -1, -1}), Water({-1, 1, -1}), 
                Water({ 1, -1, -1}), Water({ 1, 1, -1}), 
                Water({-1, -1,  1}), Water({-1, 1,  1}),
                Water({ 1, -1,  1}), Water({ 1, 1,  1})
            };
            Molecule protein({Body{a, w}});
            set_unity_charge(protein);

            invoke_for_all_nongrid_histogram_manager_variants(
                []<template<bool> class MANAGER>(const Molecule& protein, const auto& target) {
                    run_test1<MANAGER>(protein, target);
                },
                protein, p_exp
            );
            // grid-based doesn't make sense for a water-only system and will throw an exception - excluded volume is based on atomic volumes
            // hm_mt_ff_grid 
            // hm_mt_ff_grid_surface
            // hm_mt_ff_grid_scalable_exv
        }

        SECTION("both waters and atoms") {
            // the following just describes the eight corners of a cube centered at origo, with an additional atom at the very middle
            std::vector<AtomFF> b1 = {AtomFF({-1, -1, -1}, form_factor::form_factor_t::C), AtomFF({-1, 1, -1}, form_factor::form_factor_t::C)};
            std::vector<AtomFF> b2 = {AtomFF({ 1, -1, -1}, form_factor::form_factor_t::C), AtomFF({ 1, 1, -1}, form_factor::form_factor_t::C)};
            std::vector<AtomFF> b3 = {AtomFF({-1, -1,  1}, form_factor::form_factor_t::C), AtomFF({-1, 1,  1}, form_factor::form_factor_t::C)};
            std::vector<Water> w = {Water({1, -1,  1}), Water({1, 1, 1})};
            std::vector<Body> a = {Body(b1, w), Body(b2), Body(b3)};
            Molecule protein(a);
            set_unity_charge(protein);

            invoke_for_all_histogram_manager_variants(
                []<typename MANAGER>(const Molecule& protein, const auto& target) {
                    run_test1<MANAGER>(protein, target);
                },
                []<template<bool> class MANAGER>(const Molecule& protein, const auto& target) {
                    run_test1<MANAGER>(protein, target);
                },
                protein, p_exp                
            );
        }
    }
}

template<typename MANAGER>
static void run_test2(const Molecule& protein, const auto& target) {
    form_factor::manager::use_form_factors(protein); // the manager is constructed directly, bypassing the factory which normally selects these
    auto h = MANAGER(&protein).calculate_all();
    REQUIRE(compare_hist_approx(h->get_weighted_counts(), target));
}

template<template<bool> class MANAGER>
static void run_test2(const Molecule& protein, const auto& target) {
    form_factor::manager::use_form_factors(protein); // the manager is constructed directly, bypassing the factory which normally selects these
    auto h1 = MANAGER<false>(&protein).calculate_all();
    REQUIRE(compare_hist_approx(h1->get_weighted_counts(), target));

    auto h2 = MANAGER<true>(&protein).calculate_all();
    REQUIRE(compare_hist_approx(h2->get_weighted_counts(), target));
}

template<typename MANAGER>
static void run_test_atom_order_invariance(const Molecule& original, const Molecule& permuted) {
    form_factor::manager::use_form_factors(original); // the manager is constructed directly, bypassing the factory which normally selects these
    auto h1 = MANAGER(&original).calculate_all();
    auto h2 = MANAGER(&permuted).calculate_all();
    REQUIRE(compare_hist(h1->debye_transform(), h2->debye_transform()));
}

template<template<bool> class MANAGER>
static void run_test_atom_order_invariance(const Molecule& original, const Molecule& permuted) {
    form_factor::manager::use_form_factors(original); // the manager is constructed directly, bypassing the factory which normally selects these
    auto h1 = MANAGER<false>(&original).calculate_all();
    auto h2 = MANAGER<false>(&permuted).calculate_all();
    REQUIRE(compare_hist(h1->debye_transform(), h2->debye_transform()));

    auto h3 = MANAGER<true>(&original).calculate_all();
    auto h4 = MANAGER<true>(&permuted).calculate_all();
    REQUIRE(compare_hist(h3->debye_transform(), h4->debye_transform()));
}

TEST_CASE("HistogramManager::calculate_all real data", "[gpu]") {
    settings::exv::exv_method = settings::exv::ExvMethod::None; // the expected histograms use the unmodified atomic weights
    settings::molecule::implicit_hydrogens = false;
    settings::general::verbose = false;

    Molecule protein("tests/files/2epe.pdb");
    protein.generate_new_hydration();
    auto p_exp = protein.get_histogram();

    invoke_for_all_histogram_manager_variants(
        []<typename MANAGER>(const Molecule& protein, const auto& target) {
            run_test2<MANAGER>(protein, target);
        },
        []<template<bool> class MANAGER>(const Molecule& protein, const auto& target) {
            run_test2<MANAGER>(protein, target);
        },
        protein, p_exp->get_weighted_counts()
    );
}

TEST_CASE("HistogramManager::calculate_all is invariant to atom ordering", "[gpu]") {
    settings::molecule::implicit_hydrogens = false;
    settings::general::verbose = false;

    for (const auto& filename : {"tests/files/2epe.pdb", "tests/files/c60.pdb", "tests/files/diamond.pdb"}) {
        SECTION(filename) {
            Molecule original(filename);
            Molecule permuted(filename);
            for (auto& body : permuted.get_bodies()) {
                std::shuffle(body.get_atoms().begin(), body.get_atoms().end(), ausaxs::random::generator());
            }

            invoke_for_all_histogram_manager_variants(
                []<typename MANAGER>(const Molecule& original, const Molecule& permuted) {
                    run_test_atom_order_invariance<MANAGER>(original, permuted);
                },
                []<template<bool> class MANAGER>(const Molecule& original, const Molecule& permuted) {
                    run_test_atom_order_invariance<MANAGER>(original, permuted);
                },
                original, permuted
            );
        }
    }
}

TEST_CASE("PartialHistogramManager::get_probe") {
    settings::general::verbose = false;
    Molecule protein("tests/files/2epe.pdb");
    auto phm = hist::PartialHistogramManager<false>(&protein);
    auto* sm = phm.get_state_manager();

    // check the signalling object is correct
    CHECK(phm.get_probe(0) == sm->get_probe(0)); 

    // check that it links to the state manager
    sm->reset_to_false();
    phm.get_probe(0)->modified_external();
    CHECK(sm->is_externally_modified(0));
}

TEST_CASE("PartialHistogramManager::signal_modified_hydration_layer") {
    settings::general::verbose = false;
    Molecule protein("tests/files/2epe.pdb");
    auto phm = hist::PartialHistogramManager<false>(&protein);
    auto* sm = phm.get_state_manager();
    sm->reset_to_false();
    phm.signal_modified_hydration_layer();
    CHECK(sm->is_modified_hydration());
}

template<template<bool> class MANAGER>
static void run_nongrid_test1(const Molecule& protein, std::size_t expected_bins) {
    form_factor::manager::use_form_factors(protein); // the manager is constructed directly, bypassing the factory which normally selects these
    auto h1 = MANAGER<false>(&protein).calculate_all();
    REQUIRE(h1->get_d_axis().size() == expected_bins);
    auto h2 = MANAGER<true>(&protein).calculate_all();
    REQUIRE(h2->get_d_axis().size() == expected_bins);
}

template<typename MANAGER>
static void run_grid_test1(const Molecule& protein, std::size_t min_bins) {
    form_factor::manager::use_form_factors(protein); // the manager is constructed directly, bypassing the factory which normally selects these
    auto h = MANAGER(&protein).calculate_all();
    REQUIRE(h->get_d_axis().size() >= min_bins);
}
TEST_CASE("Deduced bin count: axis covers the structure") {
    settings::general::verbose = false;
    double max_dist = GENERATE(250., 500., 1000.);
    auto expected_bins = static_cast<std::size_t>(std::round(max_dist/settings::axes::bin_width) + 1);

    settings::grid::min_exv_radius = 0;
    std::vector atoms = {
        data::AtomFF({0, 0, 0}, form_factor::form_factor_t::H),
        data::AtomFF({max_dist, 0, 0}, form_factor::form_factor_t::H)
    };
    Molecule protein({Body{atoms}});
    invoke_for_all_nongrid_histogram_manager_variants(
        [expected_bins]<template<bool> class MANAGER>(const Molecule& protein) {
            run_nongrid_test1<MANAGER>(protein, expected_bins);
        },
        protein
    );

    // the grid-based managers histogram an expanded excluded volume, so they can only be bounded below
    atoms = {
        data::AtomFF({0, 0, 0}, form_factor::form_factor_t::C),
        data::AtomFF({max_dist, 0, 0}, form_factor::form_factor_t::C)
    };
    protein = Molecule({Body{atoms}});
    invoke_for_all_grid_histogram_manager_variants(
        [expected_bins]<typename MANAGER>(const Molecule& protein) {
            run_grid_test1<MANAGER>(protein, expected_bins);
        },
        protein
    );
}

template<template<bool> class MANAGER>
static void run_width_test2(const Molecule& protein) {
    form_factor::manager::use_form_factors(protein); // the manager is constructed directly, bypassing the factory which normally selects these
    auto h1 = MANAGER<false>(&protein).calculate_all();
    REQUIRE_THAT(h1->get_d_axis()[1] - h1->get_d_axis()[0], Catch::Matchers::WithinAbs(settings::axes::bin_width, 1e-9));
    auto h2 = MANAGER<true>(&protein).calculate_all();
    REQUIRE_THAT(h2->get_d_axis()[1] - h2->get_d_axis()[0], Catch::Matchers::WithinAbs(settings::axes::bin_width, 1e-9));
}

template<typename MANAGER>
static void run_width_test2(const Molecule& protein) {
    form_factor::manager::use_form_factors(protein); // the manager is constructed directly, bypassing the factory which normally selects these
    auto h = MANAGER(&protein).calculate_all();
    REQUIRE_THAT(h->get_d_axis()[1] - h->get_d_axis()[0], Catch::Matchers::WithinAbs(settings::axes::bin_width, 1e-9));
}
TEST_CASE("Custom bin width: respected by managers", "[gpu]") {
    settings::general::verbose = false;
    settings::axes::bin_width = GENERATE(0.1, 0.05, 0.02);

    Molecule protein({Body{SimpleCube::get_atoms()}});
    invoke_for_all_histogram_manager_variants(
        []<typename MANAGER>(const Molecule& protein) {
            run_width_test2<MANAGER>(protein);
        },
        []<template<bool> class MANAGER>(const Molecule& protein) {
            run_width_test2<MANAGER>(protein);
        },
        protein
    );
}

template<typename MANAGER>
static void run_test3(const Molecule& protein, const auto& target) {
    form_factor::manager::use_form_factors(protein); // the manager is constructed directly, bypassing the factory which normally selects these
    auto h = MANAGER(&protein).calculate_all();
    REQUIRE(compare_hist(get_raw_counts(h.get()), target));
}
template<template<bool> class MANAGER>
static void run_test3(const Molecule& protein, const auto& target) {
    form_factor::manager::use_form_factors(protein); // the manager is constructed directly, bypassing the factory which normally selects these
    auto h1 = MANAGER<false>(&protein).calculate_all();
    REQUIRE(compare_hist(get_raw_counts(h1.get()), target));
    auto h2 = MANAGER<true>(&protein).calculate_all();
    REQUIRE(compare_hist(get_raw_counts(h2.get()), target));
}
TEST_CASE("Custom bin width: varying widths agree with analytical result", "[gpu]") {
    settings::exv::exv_method = settings::exv::ExvMethod::None; // the expected histograms use the unmodified atomic weights
    settings::general::verbose = false;

    static auto calc_exp = [] (double width) {
        std::vector<double> res(static_cast<std::size_t>(std::round(3.5/width)+1));
        res[0] = 8;
        res[static_cast<std::size_t>(std::round(2/width))] += 8*3;
        res[static_cast<std::size_t>(std::round(std::sqrt(8)/width))] += 8*3;
        res[static_cast<std::size_t>(std::round(std::sqrt(12)/width))] += 8*1;
        return res;
    };

    settings::axes::bin_width = GENERATE(0.1, 0.05, 0.02);
    Molecule protein({Body{SimpleCube::get_atoms()}});
    set_unity_charge(protein);

    invoke_for_all_histogram_manager_variants(
        []<typename MANAGER>(const Molecule& protein, const auto& target) {
            run_test3<MANAGER>(protein, target);
        },
        []<template<bool> class MANAGER>(const Molecule& protein, const auto& target) {
            run_test3<MANAGER>(protein, target);
        },
        protein, calc_exp(settings::axes::bin_width)
    );
}

static auto avg_deviation = [] (const std::vector<double>& a, const std::vector<double>& b) {
    double total_dev = 0;
    for (std::size_t i = 0; i < a.size(); ++i) {
        total_dev += std::abs(a[i]-b[i])/b[i];
    }
    return total_dev/static_cast<double>(a.size());
};
template<template<bool> class MANAGER>
static void run_test5(const Molecule& protein, const std::vector<double>& exact) {
    form_factor::manager::use_form_factors(protein); // the manager is constructed directly, bypassing the factory which normally selects these
    settings::axes::bin_width = 0.5;
    auto target_dev = avg_deviation(
        MANAGER<true>(&protein).calculate_all()->debye_transform().get_intensity(),
        exact
    );
    for (auto width : {0.25, 0.15, 0.1}) {
        settings::axes::bin_width = width;
        auto iq = MANAGER<true>(&protein).calculate_all()->debye_transform().get_intensity();
        REQUIRE(avg_deviation(iq, exact) <= target_dev*1.001); // allow numerical noise
    }
}
TEST_CASE("Custom bin width: smaller widths increase accuracy", "[gpu]") {
    settings::general::verbose = false;
    settings::molecule::implicit_hydrogens = false;

    Molecule protein("tests/files/c60.pdb");
    auto exact = hist::exact_debye_transform(protein, constants::axes::q_axis.sub_axis_covering(settings::axes::qmin, settings::axes::qmax).as_vector());
    invoke_for_all_nongrid_histogram_manager_variants(
        []<template<bool> class MANAGER>(const Molecule& protein, const std::vector<double>& exact) {
            run_test5<MANAGER>(protein, exact);
        },
        protein, exact
    );
}
template<template<bool> class MANAGER>
static void run_test6(const Molecule& protein) {
    form_factor::manager::use_form_factors(protein); // the manager is constructed directly, bypassing the factory which normally selects these
    for (auto width : {0.15, 0.1, 0.05}) {
        settings::axes::bin_width = width;
        auto unweighted = MANAGER<false>(&protein).calculate_all()->debye_transform().get_intensity();
        auto weighted = MANAGER<true>(&protein).calculate_all()->debye_transform().get_intensity();
        INFO("width " << width);
        REQUIRE(avg_deviation(unweighted, weighted) < 0.01);
    }
}
TEST_CASE("Custom bin width: unweighted bins transform with their own width", "[gpu]") {
    // unweighted bins carry no distance axis of their own, so their Debye transform must not borrow the default table's,
    // which is precomputed for the default width. On a disordered structure the two binnings then agree closely.
    settings::general::verbose = false;
    settings::molecule::implicit_hydrogens = false;

    Molecule protein("tests/files/2epe.pdb");
    protein.clear_hydration();
    invoke_for_all_nongrid_histogram_manager_variants(
        []<template<bool> class MANAGER>(const Molecule& protein) {
            run_test6<MANAGER>(protein);
        },
        protein
    );
}

namespace {
    using FFHistogram = hist::ScatteringModelExvBase;

    // two coincident C atoms and two coincident waters, whose distinct pairs share the first bin with the self-correlations
    Molecule make_molecule() {
        return Molecule({
            Body{
                std::vector{AtomFF({0, 0, 0}, ff_t::C), AtomFF({0, 0, 0}, ff_t::C), AtomFF({3, 0, 0}, ff_t::O)},
                std::vector{Water({0, 3, 0}), Water({0, 3, 0})}
            },
            Body{std::vector{AtomFF({10, 0, 0}, ff_t::C)}, std::vector{Water({10, 3, 0})}}
        });
    }

    struct Expected {
        double self_c, bin0_c;   // the self-correlation weight of the C slot, and the first bin of its diagonal partial
        double self_o, bin0_o;   // the same for the O slot
        double self_ww, bin0_ww; // the same for the waters
    };

    void check(std::unique_ptr<hist::IScatteringModel> result, const Expected& expected) {
        auto* ff = dynamic_cast<FFHistogram*>(result.get());
        REQUIRE(ff != nullptr);
        auto map = form_factor::manager::get_active_mapping();
        int c = map[static_cast<int>(ff_t::C)], o = map[static_cast<int>(ff_t::O)];

        const auto& p_aa = ff->get_raw_aa_counts_by_ff();
        CHECK(ff->get_aa_self_weights()[c] == expected.self_c);
        CHECK(p_aa.index(c, c, 0) == expected.bin0_c);
        CHECK(ff->get_aa_self_weights()[o] == expected.self_o);
        CHECK(p_aa.index(o, o, 0) == expected.bin0_o);
        CHECK(ff->get_ww_self_weight() == expected.self_ww);
        CHECK(ff->get_raw_ww_counts_by_ff().index(0) == expected.bin0_ww);
    }
}

TEST_CASE("HistogramManager: self-correlation weights exclude coincident distinct points", "[gpu]") {
    settings::exv::exv_method = settings::exv::ExvMethod::Fraser; // a form factor model, so every manager returns a form factor scattering model
    settings::general::verbose = false;
    settings::molecule::implicit_hydrogens = false;
    settings::grid::min_bins = 100;

    auto molecule = make_molecule();
    form_factor::manager::use_form_factors(molecule); // the managers are constructed directly, bypassing the factory which normally selects these

    // 3 C atoms, of which 2 coincide; 1 O atom; 3 waters, of which 2 coincide. a coincident pair counts twice, once in either order
    Expected expected{.self_c = 3, .bin0_c = 3+2, .self_o = 1, .bin0_o = 1, .self_ww = 3, .bin0_ww = 3+2};

    SECTION("HistogramManagerMTFFAvg") {
        check(hist::HistogramManagerMTFFAvg<true>(&molecule).calculate_all(), expected);
        check(hist::HistogramManagerMTFFAvg<false>(&molecule).calculate_all(), expected);
    }

    SECTION("HistogramManagerMTFFExplicit") {
        check(hist::HistogramManagerMTFFExplicit<true>(&molecule).calculate_all(), expected);
    }

    SECTION("HistogramManagerMTFFGrid") {
        check(hist::HistogramManagerMTFFGrid(&molecule).calculate_all(), expected);
    }

    SECTION("PartialHistogramManagerMTFF") {
        hist::PartialHistogramManagerMTFF<true> manager(&molecule);
        check(manager.calculate_all(), expected);
        check(manager.calculate_all(), expected); // the self-correlations are not recalculated, so their weights must persist
    }

    SECTION("symmetry managers") {
        // one copy of the second body, far away from everything else
        molecule.get_body(1).symmetry().add(std::make_unique<symmetry::CyclicSymmetry>(
            Vector3<double>{0, 0, 0}, Vector3<double>{0, 0, 50}, Vector3<double>{0, 0, 1}, 0, 1
        ));
        expected.self_c += 1;
        expected.bin0_c += 1;

        check(hist::SymmetryManagerMTFF<true>(&molecule).calculate_all(), expected);

        hist::PartialSymmetryManagerMTFF<true> manager(&molecule);
        check(manager.calculate_all(), expected);
        check(manager.calculate_all(), expected);
    }
}
