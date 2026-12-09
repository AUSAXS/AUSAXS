#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <data/Body.h>
#include <data/Molecule.h>
#include <data/atoms/AtomFF.h>
#include <em/ImageStack.h>
#include <em/manager/SimpleProteinManager.h>
#include <em/manager/SmartProteinManager.h>
#include <hist/scattering_model/IScatteringModel.h>
#include <hydrate/generation/RadialHydration.h>
#include <settings/All.h>

#include <support/hist_test_helper.h>

#include <limits>

using namespace ausaxs;

struct fixture {
    fixture() {
        stack = std::make_unique<em::ImageStack>("tests/files/A2M_2020_Q4.ccp4");
        manager = std::make_unique<em::managers::SmartProteinManager>(stack.get());
    }

    std::unique_ptr<em::ImageStack> stack;
    std::unique_ptr<em::managers::SmartProteinManager> manager;
};

TEST_CASE_METHOD(fixture, "SmartProteinManager::SmartProteinManager") {
    SECTION("ImageStackBase*") {
        CHECK(!manager->get_charge_levels().empty());
    }
}

TEST_CASE_METHOD(fixture, "SmartProteinManager::set_charge_levels") {
    std::vector<double> charge_levels = {1, 2, 3};
    manager->set_charge_levels(charge_levels);
    CHECK(manager->get_charge_levels() == std::vector<double>{1, 2, 3, std::numeric_limits<double>::max()});

    // maps in absolute units can have levels far above any fixed sentinel
    manager->set_charge_levels({1e5, 2e5});
    CHECK(manager->get_charge_levels().back() == std::numeric_limits<double>::max());
}

TEST_CASE_METHOD(fixture, "SmartProteinManager::get_protein") {
    // we just check the size of the returned protein
    int size = manager->get_protein(2)->size_atom();
    CHECK(size != 0);
    CHECK(manager->get_protein(1)->size_atom() > size);
    CHECK(manager->get_protein(3)->size_atom() < size);
    CHECK(manager->get_protein(2)->size_atom() == size);
}

TEST_CASE_METHOD(fixture, "SmartProteinManager::get_histogram") {
    hydrate::RadialHydration::set_noise_generator([] () {return Vector3<double>{0, 0, 0};});
    CHECK(manager->get_histogram(1)->get_weighted_counts() == manager->get_protein(1)->get_histogram()->get_weighted_counts());
}

// SmartProteinManager used to switch Molecule::initialize() off process-wide and never switch it
// back, so every later move-assign silently kept a histogram manager bound to the destination's old bodies.
TEST_CASE("SmartProteinManager: driving the manager does not leak into later Molecule moves") {
    settings::molecule::implicit_hydrogens = false;

    auto build = [] (int n) {
        std::vector<data::Body> bodies;
        bodies.reserve(n);
        for (int b = 0; b < n; ++b) {
            std::vector<data::AtomFF> atoms;
            atoms.reserve(10);
            for (int i = 0; i < 10; ++i) {
                atoms.emplace_back(Vector3<double>(i*1.5 + b*20., b*5., 0), form_factor::form_factor_t::C);
            }
            bodies.emplace_back(std::move(atoms));
        }
        return data::Molecule(std::move(bodies));
    };

    em::ImageStack stack("tests/files/A2M_2020_Q4.ccp4");
    em::managers::SmartProteinManager manager(&stack);
    REQUIRE(manager.get_protein(2)->size_atom() != 0);          // drives update_protein at least once

    data::Molecule dst = build(2);
    dst.set_histogram_manager(settings::hist::HistogramManagerChoice::PartialHistogramManagerMT);
    REQUIRE(!dst.get_histogram()->get_weighted_counts().empty()); // force the manager into existence
    dst = build(3);                                              // bodies come from the source; the manager must not survive

    data::Molecule ref = build(3);
    REQUIRE(dst.size_body() == 3);
    CHECK(dst.get_histogram()->get_weighted_counts() == ref.get_histogram()->get_weighted_counts());
}

TEST_CASE("SmartProteinManager::generate_protein") {
    settings::em::sample_frequency = 4;

    // ensure hydration shell is deterministic
    hydrate::RadialHydration::set_noise_generator([] () {return Vector3<double>{0, 0, 0};});

    // alpha as the outer loop to ensure the protein is generated anew every time
    em::ImageStack images("tests/files/A2M_2020_Q4.ccp4");
    for (int alpha = 16; alpha < 24; ++alpha) {
        images.set_protein_manager(std::make_unique<em::managers::SimpleProteinManager>(&images));
        hist::ScatteringProfile hist = images.get_histogram(alpha)->debye_transform();
        for (int charge_levels = 20; charge_levels < 100; charge_levels += 20) {
            settings::em::charge_levels = charge_levels;
            images.set_protein_manager(std::make_unique<em::managers::SmartProteinManager>(&images));
            REQUIRE(static_cast<int>(images.get_protein_manager()->get_charge_levels().size()) == charge_levels+1);
            auto hist2 = images.get_histogram(alpha);
            REQUIRE(compare_hist(hist, images.get_histogram(alpha)->debye_transform()));
        }
    }
}

TEST_CASE("SmartProteinManager::update_protein") {
    settings::em::sample_frequency = 3;

    // ensure hydration shell is deterministic
    hydrate::RadialHydration::set_noise_generator([] () {return Vector3<double>{0, 0, 0};});

    // alpha as the inner loop to check the protein update functionality 
    int alpha_min = 16, alpha_max = 24;
    em::ImageStack images("tests/files/A2M_2020_Q4.ccp4");
    std::unordered_map<double, hist::ScatteringProfile> hists;
    images.set_protein_manager(std::make_unique<em::managers::SimpleProteinManager>(&images));
    for (int alpha = alpha_min; alpha < alpha_max; ++alpha) {
        hists[alpha] = images.get_histogram(alpha)->debye_transform();
    }

    for (int charge_levels = 10; charge_levels < 50; charge_levels += 10) {
        for (int alpha = alpha_min; alpha < alpha_max; ++alpha) {
            settings::em::charge_levels = charge_levels;
            images.set_protein_manager(std::make_unique<em::managers::SmartProteinManager>(&images));
            REQUIRE(static_cast<int>(images.get_protein_manager()->get_charge_levels().size()) == charge_levels+1);
            REQUIRE(compare_hist(hists.at(alpha), images.get_histogram(alpha)->debye_transform()));
        }
    }
}

TEST_CASE("SmartProteinManager: consistency") {
    settings::general::verbose = false;
    settings::general::supplementary_plots = false;
    settings::em::sample_frequency = 3;
    settings::em::alpha_levels = {6, 8};
    settings::em::save_pdb = false;
    settings::fit::max_iterations = 20;
    hydrate::RadialHydration::set_noise_generator([] () {return Vector3<double>{0, 0, 0};});

    // we need a hydration-sensitive map for this test
    em::ImageStack images("tests/files/emd_24889.map");
    auto res = images.fit("tests/files/SASDJG5.dat");
    for (int charge_levels = 10; charge_levels < 50; charge_levels+= 10) {
        settings::em::charge_levels = charge_levels;
        images.set_protein_manager(std::make_unique<em::managers::SmartProteinManager>(&images));
        REQUIRE(static_cast<int>(images.get_protein_manager()->get_charge_levels().size()) == charge_levels+1);
        REQUIRE_THAT(images.fit("tests/files/SASDJG5.dat")->fval, Catch::Matchers::WithinRel(res->fval, 1e-3));
    }
}