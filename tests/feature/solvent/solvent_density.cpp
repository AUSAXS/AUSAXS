#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <data/Body.h>
#include <data/Molecule.h>
#include <dataset/Dataset.h>
#include <form_factor/lookup/FormFactorManager.h>
#include <hist/detail/CompactCoordinatesFactory.h>
#include <hist/detail/LatticeFFT.h>
#include <hist/scattering_model/ExactDebyeCalculator.h>
#include <hist/scattering_model/IScatteringModelExv.h>
#include <math/MatrixUtils.h>
#include <settings/All.h>
#include <solvent/BulkWater.h>
#include <solvent/SolventDensity.h>
#include <solvent/SolventScattering.h>
#include <solvent/SolventTables.h>

#include <algorithm>
#include <cmath>
#include <numbers>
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
            if (std::ranges::any_of(protein.iterate_atoms(), [p = density.position(i)] (const auto& a) {return a.coordinates().distance2(p) < 1;})) {
                CHECK_THAT(density.excess[i], Catch::Matchers::WithinAbs(empty, 1e-2*std::abs(empty)));
                ++inside;
            }
        }
        CHECK(0 < inside);
    }

    SECTION("displaced volume converges with the spacing") {
        double fine = solvent::SolventDensity::create(&protein, 0.5).displaced_volume();
        CHECK_THAT(density.displaced_volume(), Catch::Matchers::WithinRel(fine, 0.005));
    }

    SECTION("explicit hydrogens do not change the solvent") {
        // the atoms are recognized by the hydrogens bound to them, rather than by their form factor type
        Molecule implicit("tests/files/SASDJQ4.pdb");
        settings::general::keep_hydrogens = true;
        settings::validate_settings();
        Molecule hydrogens("tests/files/SASDJQ4.pdb");
        REQUIRE(implicit.size_atom() < hydrogens.size_atom());
        double expected = solvent::SolventDensity::create(&implicit, 1).displaced_volume();
        // not identical, since a few of the N-termini have more hydrogens in the file than are added implicitly
        CHECK_THAT(solvent::SolventDensity::create(&hydrogens, 1).displaced_volume(), Catch::Matchers::WithinRel(expected, 0.003));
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
    Molecule protein("tests/files/2epe.pdb");
    auto density = solvent::SolventDensity::create(&protein, 3); // coarse, since the exact sum is slow
    std::vector<Water> waters;
    for (int i = 0; i < static_cast<int>(density.excess.size()); ++i) {
        waters.emplace_back(density.position(i));
        waters.back().weight() = density.excess[i];
    }
    Molecule solvent({Body(std::vector<AtomFF>{}, waters)});

    auto pairs = hist::detail::lattice::self_correlation(density.excess, density.extent);
    std::vector<double> q = {0.01, 0.1, 0.25, 0.5, 1, 1.5};
    auto expected = hist::exact_debye_transform(solvent, q);
    for (int i = 0; i < static_cast<int>(q.size()); ++i) {
        double sum = pairs[0];
        for (int n = 1; n < static_cast<int>(pairs.size()); ++n) {
            double x = q[i]*std::sqrt(n)*density.spacing;
            sum += pairs[n]*std::sin(x)/x;
        }
        CHECK_THAT(sum*std::exp(-q[i]*q[i]), Catch::Matchers::WithinRel(expected[i], 1e-2));
    }
}

TEST_CASE("AtomSolventScattering::amplitude") {
    use_solvent_density();
    Molecule protein("tests/files/2epe.pdb");
    auto h = protein.get_histogram(); // selects the active form factors
    auto density = solvent::SolventDensity::create(&protein, 2);
    auto atoms = hist::detail::factory::construct_from_atoms<true>(&protein);
    solvent::AtomSolventScattering scattering(atoms, density);

    const auto& types = form_factor::manager::get_active_indices();
    for (double q : {0.01, 0.2, 0.5, 1.}) {
        double expected = 0, scale = 0;
        for (int t = 0; t < static_cast<int>(atoms.size()); ++t) {
            if (atoms[t].empty()) {continue;}
            double f = form_factor::manager::evaluate(static_cast<form_factor::form_factor_t>(types[t]), q);
            for (int i = 0; i < atoms[t].size(); ++i) {
                Vector3<double> p(atoms[t].x(i), atoms[t].y(i), atoms[t].z(i));
                for (int j = 0; j < static_cast<int>(density.excess.size()); ++j) {
                    if (density.excess[j] == 0) {continue;}
                    double x = q*p.distance(density.position(j));
                    expected += f*density.excess[j]*std::sin(x)/x;
                }
                scale += f*f;
            }
        }
        // the amplitude has zeros, so the error is measured against the scattering of the atoms on their own
        expected /= solvent::SolventDensity::smoothing(q, density.spacing);
        CHECK_THAT(scattering.amplitude(q), Catch::Matchers::WithinAbs(expected, 1e-3*scale));
    }
}

// a Gaussian density, whose scattering is known in closed form
TEST_CASE("SolventScattering::intensity") {
    using std::numbers::pi;
    constexpr double n = solvent::bulk_water::number_density;
    double sigma = GENERATE(1.5, 3, 5);
    solvent::SolventDensity density;
    density.spacing = 1;
    int half = static_cast<int>(6*sigma), size = 2*half + 1;
    density.extent = {size, size, size};
    auto smoothed = [&] (int i) { // see SolventDensity::create
        auto w = [&] (double x) {return std::exp(-x*x/(2*sigma*sigma));};
        return (w(i - 0.5) + 2*w(i) + w(i + 0.5))/4;
    };
    for (int i = -half; i <= half; ++i) {
        for (int j = -half; j <= half; ++j) {
            for (int k = -half; k <= half; ++k) {density.excess.emplace_back(-n*smoothed(i)*smoothed(j)*smoothed(k));}
        }
    }
    solvent::SolventScattering scattering(density);

    double displaced = n*std::pow(2*pi*sigma*sigma, 1.5);
    for (double q : {0.05, 0.3, 0.6, 1., 2.}) {
        double pairs = std::pow(displaced, 2)*std::exp(-std::pow(q*sigma, 2));
        double expected = pairs - displaced*solvent::bulk_water::structure_factor(q);
        CHECK_THAT(scattering.intensity(q, {.amplitude = 1, .self = 1})/displaced, Catch::Matchers::WithinAbs(expected/displaced, 1e-3));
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

    SECTION("invariant to the pose") {
        protein.get_body(0).rotate(matrix::rotation_matrix<double>({1, 2, 3}, 1));
        protein.get_body(0).translate({0.3, 0.5, 0.7});
        auto I_moved = protein.get_histogram()->debye_transform();
        for (int i = 0; i < static_cast<int>(I.size()); ++i) {CHECK_THAT(I_moved[i], Catch::Matchers::WithinRel(I[i], 0.03));}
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
