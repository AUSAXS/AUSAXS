#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <data/Body.h>
#include <data/Molecule.h>
#include <dataset/Dataset.h>
#include <hist/detail/LatticeFFT.h>
#include <hist/scattering_model/ExactDebyeCalculator.h>
#include <hist/scattering_model/IScatteringModelExv.h>
#include <settings/All.h>
#include <solvent/BulkWater.h>
#include <solvent/SolventDensity.h>
#include <solvent/SolventScattering.h>

#include <algorithm>
#include <cmath>
#include <numeric>

using namespace ausaxs;
using namespace ausaxs::data;

namespace {
    void use_solvent_density() {
        settings::general::verbose = false;
        settings::exv::exv_method = settings::exv::ExvMethod::SolventDensity;
        settings::validate_settings();
    }
}

TEST_CASE("BulkWater::structure_factor") {
    CHECK_THAT(solvent::bulk_water::structure_factor(0), Catch::Matchers::WithinAbs(0.07, 0.01)); // the compressibility of water

    // water is dominated by a single peak around 2 Å^-1, and is uncorrelated at large angles
    double peak = 0, height = 0;
    for (double q = 0; q < 6; q += 0.05) {
        if (double S = solvent::bulk_water::structure_factor(q); height < S) {height = S; peak = q;}
    }
    CHECK((1.8 < peak && peak < 3));
    CHECK_THAT(solvent::bulk_water::structure_factor(15), Catch::Matchers::WithinAbs(1, 0.05));
}

TEST_CASE("SolventDensity::create") {
    settings::general::verbose = false;
    Molecule protein("tests/files/2epe.pdb");
    auto density = solvent::SolventDensity::create(&protein, 1);

    SECTION("no solvent inside the molecule") {
        double empty = -solvent::bulk_water::number_density;
        int inside = 0;
        for (int i = 0; i < static_cast<int>(density.excess.size()); ++i) {
            CHECK(empty - 1e-6 <= density.excess[i]);
            if (std::ranges::any_of(protein.iterate_atoms(), [p = density.position(i)] (const auto& a) {return a.coordinates().distance2(p) < 1.5*1.5;})) {
                CHECK_THAT(density.excess[i], Catch::Matchers::WithinAbs(empty, 1e-2*std::abs(empty)));
                ++inside;
            }
        }
        CHECK(0 < inside);
    }

    SECTION("displaced volume converges with the spacing") {
        double fine = solvent::SolventDensity::create(&protein, 0.5).displaced_volume();
        CHECK_THAT(density.displaced_volume(), Catch::Matchers::WithinRel(fine, 0.02));
    }

    SECTION("waters are ignored") {
        protein.generate_new_hydration();
        REQUIRE(protein.size_water() != 0);
        CHECK(solvent::SolventDensity::create(&protein, 1).excess == density.excess);
    }
}

// the correlation of a field with both signs, compared with the exact Debye sum over waters of the same weights
TEST_CASE("lattice::self_correlation: signed field") {
    settings::general::verbose = false;
    constexpr double bin_width = 0.05;
    Molecule protein("tests/files/2epe.pdb");
    auto density = solvent::SolventDensity::create(&protein, 3); // coarse, since the exact sum is slow
    std::vector<Water> waters;
    for (int i = 0; i < static_cast<int>(density.excess.size()); ++i) {
        waters.emplace_back(density.position(i));
        waters.back().weight() = density.excess[i];
    }
    Molecule solvent({Body(std::vector<AtomFF>{}, waters)});

    std::vector<hist::detail::WeightedEntry> pairs(5000);
    hist::detail::lattice::self_correlation(density.excess, density.extent, [&] (const std::array<int, 3>& d, double count) {
        double distance = std::hypot(d[0], d[1], d[2])*density.spacing;
        pairs[static_cast<int>(std::round(distance/bin_width))] += {count, count*distance};
    });

    std::vector<double> q = {0.01, 0.1, 0.25, 0.5, 1, 1.5};
    auto expected = hist::exact_debye_transform(solvent, q);
    for (int i = 0; i < static_cast<int>(q.size()); ++i) {
        CHECK_THAT(solvent::debye_sum(pairs, bin_width, q[i])*std::exp(-q[i]*q[i]), Catch::Matchers::WithinRel(expected[i], 1e-2));
    }
}

TEST_CASE("ScatteringModelSolventDensity") {
    use_solvent_density();
    Molecule protein("tests/files/2epe.pdb");
    auto h = protein.get_histogram();
    auto I = h->debye_transform();

    SECTION("no hydration shell is generated or fitted") {
        CHECK(settings::hydrate::hydration_strategy == settings::hydrate::HydrationStrategy::NoStrategy);
        CHECK_FALSE(settings::fit::fit_hydration);
    }

    SECTION("waters are ignored") {
        Molecule dry("tests/files/2epe.pdb");
        dry.clear_hydration();
        auto I_dry = dry.get_histogram()->debye_transform();
        for (int i = 0; i < static_cast<int>(I.size()); ++i) {CHECK_THAT(I_dry[i], Catch::Matchers::WithinRel(I[i], 1e-6));}
    }

    SECTION("wide angles continue the tabulated axis") {
        // any point beyond the default axis makes all of them bypass the tabulated form factors
        std::vector<double> q = {0.01, 0.1, 0.3, 0.5, 0.8, 0.95}, q_wide = q;
        q_wide.emplace_back(3);
        auto expected = h->debye_transform(q);
        auto wide = h->debye_transform(q_wide);
        for (int i = 0; i < static_cast<int>(q.size()); ++i) {CHECK_THAT(wide.y(i), Catch::Matchers::WithinRel(expected.y(i), 1e-2));}
    }

    SECTION("profiles sum to the total") {
        auto* h_exv = dynamic_cast<hist::IScatteringModelExv*>(h.get());
        REQUIRE(h_exv != nullptr);
        auto aa = h_exv->get_profile_aa(), ax = h_exv->get_profile_ax(), xx = h_exv->get_profile_xx();
        for (int i = 0; i < static_cast<int>(I.size()); ++i) {CHECK_THAT(aa[i] - ax[i] + xx[i], Catch::Matchers::WithinRel(I[i], 1e-9));}
    }
}
