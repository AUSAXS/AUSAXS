#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <data/Molecule.h>
#include <fitter/SmartFitter.h>
#include <hist/scattering_model/IScatteringModelExv.h>
#include <mini/detail/FittedParameter.h>
#include <settings/All.h>

#include <array>

using namespace ausaxs;
using namespace data;

// TEST_CASE("fitter: consistent_charge_scaling") {
//     settings::molecule::use_effective_charge = true;
//     settings::general::verbose = false;
//     settings::hist::histogram_manager = GENERATE(
//         settings::hist::HistogramManagerChoice::HistogramManager, 
//         settings::hist::HistogramManagerChoice::PartialHistogramManager,
//         settings::hist::HistogramManagerChoice::PartialHistogramManagerMT,
//         settings::hist::HistogramManagerChoice::HistogramManagerMT,
//         settings::hist::HistogramManagerChoice::HistogramManagerMTFFAvg,
//         settings::hist::HistogramManagerChoice::HistogramManagerMTFFAvg,
//         settings::hist::HistogramManagerChoice::HistogramManagerMTFFExplicit,
//         settings::hist::HistogramManagerChoice::HistogramManagerMTFFGrid
//     );

//     auto string_mapper = [] (settings::hist::HistogramManagerChoice choice) -> std::string {
//         switch (choice) {
//             case settings::hist::HistogramManagerChoice::HistogramManager: return "HistogramManager";
//             case settings::hist::HistogramManagerChoice::PartialHistogramManager: return "PartialHistogramManager";
//             case settings::hist::HistogramManagerChoice::PartialHistogramManagerMT: return "PartialHistogramManagerMT";
//             case settings::hist::HistogramManagerChoice::HistogramManagerMT: return "HistogramManagerMT";
//             case settings::hist::HistogramManagerChoice::HistogramManagerMTFFAvg: return "HistogramManagerMTFFAvg";
//             case settings::hist::HistogramManagerChoice::HistogramManagerMTFFExplicit: return "HistogramManagerMTFFExplicit";
//             case settings::hist::HistogramManagerChoice::HistogramManagerMTFFGrid: return "HistogramManagerMTFFGrid";
//             default: return "Unknown";
//         }
//     };

//     SECTION("simple, " + string_mapper(settings::hist::histogram_manager)) {
//         io::ExistingFile mfile = "tests/files/2epe.dat";
//         Molecule protein("tests/files/2epe.pdb");
//         protein.clear_hydration();
//         fitter::SmartFitter fitter(mfile, protein.get_histogram());
//         auto fit1 = fitter.fit_chi2_only();

//         protein.update_effective_charge(1.2);
//         fitter.set_model(protein.get_histogram());
//         auto fit2 = fitter.fit_chi2_only();
//         REQUIRE(fit1 != fit2);

//         protein.update_effective_charge(1.0);
//         fitter.set_model(protein.get_histogram());
//         fit2 = fitter.fit_chi2_only();
//         REQUIRE_THAT(fit1, Catch::Matchers::WithinAbs(fit2, 1e-6));
//     }
// }

class SmartFitterDebug : public fitter::SmartFitter {
    public:
        using fitter::SmartFitter::SmartFitter;
        void set_data(SimpleDataset& data) {this->data = data;}
};

TEST_CASE("SmartFitter::fit") {
    settings::molecule::implicit_hydrogens = false;
    settings::exv::exv_method = settings::exv::ExvMethod::Fraser;
    Molecule protein("tests/files/2epe.pdb");
    protein.set_histogram_manager(settings::hist::HistogramManagerChoice::HistogramManagerMT);

    SmartFitterDebug fitter({{}}, protein.get_histogram());
    auto* h = static_cast<hist::IScatteringModelExv*>(fitter.get_model());

    SECTION("hydration shell") {
        settings::fit::fit_hydration = true;
        settings::fit::fit_excluded_volume = false;
        settings::fit::fit_solvent_density = false;

        for (auto v : std::vector{0.5, 2., 5.}) {
            h->apply_water_scaling_factor(v);
            auto d = SimpleDataset::simulate(h->debye_transform().as_dataset());
            fitter.set_data(d);
            REQUIRE_THAT(fitter.fit()->get_parameter(constants::fit::Parameters::SCALING_WATER).value, Catch::Matchers::WithinAbs(v, 1e-3));
        }
    }

    SECTION("excluded volume") {
        settings::fit::fit_hydration = false;
        settings::fit::fit_excluded_volume = true;
        settings::fit::fit_solvent_density = false;

        for (auto v : std::vector{0.92, 0.96, 1.04, 1.08}) {
            h->apply_excluded_volume_scaling_factor(v);
            auto d = SimpleDataset::simulate(h->debye_transform().as_dataset());
            fitter.set_data(d);
            REQUIRE_THAT(fitter.fit()->get_parameter(constants::fit::Parameters::SCALING_EXV).value, Catch::Matchers::WithinAbs(v, 1e-3));
        }
    }

    SECTION("solvent density") {
        settings::fit::fit_hydration = false;
        settings::fit::fit_excluded_volume = false;
        settings::fit::fit_solvent_density = true;

        for (auto v : std::vector{0.95, 0.975, 1.025, 1.05}) {
            h->apply_solvent_density_scaling_factor(v);
            auto d = SimpleDataset::simulate(h->debye_transform().as_dataset());
            fitter.set_data(d);
            REQUIRE_THAT(fitter.fit()->get_parameter(constants::fit::Parameters::SCALING_RHO).value, Catch::Matchers::WithinAbs(v, 1e-3));
        }
    }

    SECTION("atomic debye waller") {
        settings::fit::fit_hydration = false;
        settings::fit::fit_excluded_volume = false;
        settings::fit::fit_solvent_density = false;
        settings::fit::fit_atomic_debye_waller = true;

        for (auto v : std::vector{0.1, 0.5, 1.0, 2.0}) {
            h->apply_atomic_debye_waller_factor(v);
            auto d = SimpleDataset::simulate(h->debye_transform().as_dataset());
            fitter.set_data(d);
            REQUIRE_THAT(fitter.fit()->get_parameter(constants::fit::Parameters::DEBYE_WALLER_ATOMIC).value, Catch::Matchers::WithinAbs(v, 1e-3));
        }
    }

    SECTION("excluded volume debye waller") {
        settings::fit::fit_hydration = false;
        settings::fit::fit_excluded_volume = false;
        settings::fit::fit_solvent_density = false;
        settings::fit::fit_atomic_debye_waller = false;
        settings::fit::fit_exv_debye_waller = true;

        for (auto v : std::vector{0.1, 0.5, 1.0, 2.0}) {
            h->apply_exv_debye_waller_factor(v);
            auto d = SimpleDataset::simulate(h->debye_transform().as_dataset());
            fitter.set_data(d);
            REQUIRE_THAT(fitter.fit()->get_parameter(constants::fit::Parameters::DEBYE_WALLER_EXV).value, Catch::Matchers::WithinAbs(v, 1e-3));
        }
    }
}

TEST_CASE("fitter: correct dof") {
    settings::general::verbose = false;
    settings::exv::exv_method = settings::exv::ExvMethod::Fraser;
    Molecule protein("tests/files/2epe.pdb");
    protein.set_histogram_manager(settings::hist::HistogramManagerChoice::HistogramManagerMT);
    SimpleDataset data("tests/files/2epe.dat");
    int size = data.size();

    settings::fit::fit_hydration = false;
    settings::fit::fit_excluded_volume = false;
    settings::fit::fit_solvent_density = false;
    settings::fit::fit_atomic_debye_waller = false;
    settings::fit::fit_exv_debye_waller = false;

    SECTION("linear only") {
        fitter::SmartFitter fitter(data, protein.get_histogram());
        REQUIRE(fitter.dof() == size-2);
        auto res = fitter.fit();
        REQUIRE(res->dof == size-2);
        CHECK(fitter.fit_chi2_only() == res->fval);
    }

    SECTION("no hydration shell") {
        settings::fit::fit_hydration = true;
        protein.clear_hydration();
        fitter::SmartFitter fitter(data, protein.get_histogram());
        REQUIRE(fitter.fit()->dof == size-2);
    }

    SECTION("SmartFitter") {
        auto fit_and_check = [size, &protein, &data] (int dof) {
            fitter::SmartFitter fitter(data);
            REQUIRE(fitter.dof() == size-dof);
            fitter.set_model(protein.get_histogram());
            auto res = fitter.fit();
            REQUIRE(res->dof == size-dof);
        };

        SECTION("single") {
            settings::fit::fit_hydration = true;
            fit_and_check(3);

            settings::fit::fit_hydration = false;
            settings::fit::fit_excluded_volume = true;
            fit_and_check(3);

            settings::fit::fit_excluded_volume = false;
            settings::fit::fit_solvent_density = true;
            fit_and_check(3);

            settings::fit::fit_solvent_density = false;
            settings::fit::fit_atomic_debye_waller = true;
            fit_and_check(3);

            settings::fit::fit_atomic_debye_waller = false;
            settings::fit::fit_exv_debye_waller = true;
            fit_and_check(3);
        }

        SECTION("double") {
            settings::fit::fit_hydration = true;
            settings::fit::fit_excluded_volume = true;
            settings::fit::fit_solvent_density = false;
            fit_and_check(4);

            settings::fit::fit_hydration = true;
            settings::fit::fit_excluded_volume = false;
            settings::fit::fit_solvent_density = true;
            fit_and_check(4);

            settings::fit::fit_hydration = false;
            settings::fit::fit_excluded_volume = true;
            settings::fit::fit_solvent_density = true;
            fit_and_check(4);

            settings::fit::fit_hydration = false;
            settings::fit::fit_excluded_volume = false;
            settings::fit::fit_solvent_density = false;
            settings::fit::fit_atomic_debye_waller = true;
            settings::fit::fit_exv_debye_waller = true;
            fit_and_check(4);
        }

        SECTION("triple") {
            settings::fit::fit_hydration = true;
            settings::fit::fit_excluded_volume = true;
            settings::fit::fit_solvent_density = true;
            fit_and_check(5);
        }

        SECTION("quadruple") {
            settings::fit::fit_hydration = true;
            settings::fit::fit_excluded_volume = true;
            settings::fit::fit_solvent_density = true;
            settings::fit::fit_atomic_debye_waller = true;
            fit_and_check(6);

            settings::fit::fit_hydration = true;
            settings::fit::fit_excluded_volume = true;
            settings::fit::fit_solvent_density = true;
            settings::fit::fit_atomic_debye_waller = false;
            settings::fit::fit_exv_debye_waller = true;
            fit_and_check(6);
        }

        SECTION("quintuple") {
            settings::fit::fit_hydration = true;
            settings::fit::fit_excluded_volume = true;
            settings::fit::fit_solvent_density = true;
            settings::fit::fit_atomic_debye_waller = true;
            settings::fit::fit_exv_debye_waller = true;
            fit_and_check(7);
        }
    }
}

// Check that the SmartFitter produces consistent fits when using different q-ranges
// This is a good but rather long test for potential memory issues or inconsistencies in the various histogram managers
TEST_CASE("SmartFitter: consistent fits using different q-ranges") {
    settings::general::verbose = false;
    settings::general::warnings = false;

    Molecule protein("tests/files/2epe.pdb");
    protein.generate_new_hydration();

    settings::fit::fit_hydration = true;
    settings::fit::fit_excluded_volume = true;
    settings::fit::fit_solvent_density = false;
    settings::fit::fit_atomic_debye_waller = false;
    settings::fit::fit_exv_debye_waller = false;

    // every kind of manager for the simple model, and the managers recalculating everything for the others.
    // GridScalable and GridSurface are left out: they currently pass, take too long to run, are somewhat unstable, and are not used that often anyway
    constexpr std::array other_exv = {settings::exv::ExvMethod::Average, settings::exv::ExvMethod::Fraser, settings::exv::ExvMethod::Grid, settings::exv::ExvMethod::FoXS, settings::exv::ExvMethod::Pepsi, settings::exv::ExvMethod::CRYSOL};
    constexpr int kind_count = static_cast<int>(settings::hist::HistogramManagerChoice::Count);
    std::vector<std::pair<settings::hist::HistogramManagerChoice, settings::exv::ExvMethod>> managers;
    managers.reserve(kind_count + other_exv.size());
    for (int kind = 0; kind < kind_count; ++kind) {
        managers.emplace_back(static_cast<settings::hist::HistogramManagerChoice>(kind), settings::exv::ExvMethod::Simple);
    }
    for (auto exv : other_exv) {
        managers.emplace_back(settings::hist::HistogramManagerChoice::HistogramManagerMT, exv);
    }

    for (auto [kind, exv] : managers) {
        SECTION("Histogram manager: " + std::to_string(static_cast<int>(kind)) + ", excluded volume model: " + std::to_string(static_cast<int>(exv))) {
            settings::exv::exv_method = exv;
            protein.set_histogram_manager(kind);
            std::vector<double> qmin = {0.01, 0.1};
            std::vector<double> qmax = {0.5, 0.35};
            for (auto v1 : qmin) {
                settings::axes::qmin = v1;
                for (auto v2: qmax) {
                    settings::axes::qmax = v2;
                    double chi2 = 0;

                    // rerun thrice and check that the results are consistent
                    for (int i = 0; i < 3; ++i) {
                        fitter::SmartFitter fitter({"tests/files/2epe.dat"}, protein.get_histogram());
                        auto fit = fitter.fit();
                        if (i == 0) {chi2 = fit->fval;}
                        else {CHECK_THAT(fit->fval, Catch::Matchers::WithinRelMatcher(chi2, 0.02));}
                    }
                }
            }
        }
    }
}

TEST_CASE("SmartFitter: grid excluded volume fit") {
    settings::general::verbose = false;
    settings::general::warnings = false;
    settings::exv::exv_method = settings::exv::ExvMethod::GridSurface;
    settings::fit::fit_hydration = true;
    settings::fit::fit_excluded_volume = true;

    // chi2 is flat along the cx = 0 face, where a local fit from the default start (cw, cx) = (1, 1) can stop at chi2 ~308;
    // the best fit is near (0.05, 0.84) at chi2 ~115
    Molecule protein("tests/files/2epe.pdb");
    for (int i = 0; i < 10; ++i) {
        protein.generate_new_hydration();
        fitter::SmartFitter fitter({"tests/files/2epe.dat"}, protein.get_histogram());
        auto fit = fitter.fit();
        CHECK(0.5 < fit->get_parameter(constants::fit::Parameters::SCALING_EXV).value);
        CHECK(fit->fval < 120);
    }
}
