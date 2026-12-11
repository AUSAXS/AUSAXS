#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <support/exact_grid.h>
#include <support/hist_test_helper.h>

#include <constants/Constants.h>
#include <data/Body.h>
#include <data/Molecule.h>
#include <data/symmetry/CyclicSymmetry.h>
#include <fitter/SmartFitter.h>
#include <grid/Grid.h>
#include <grid/detail/GridMember.h>  // IWYU pragma: keep
#include <hist/histogram_manager/HistogramManager.h>
#include <hist/histogram_manager/HistogramManagerMT.h>
#include <hist/histogram_manager/PartialHistogramManagerMT.h>
#include <hist/scattering_model/ExactDebyeCalculator.h>
#include <hist/scattering_model/ScatteringModelSimple.h>  // IWYU pragma: keep
#include <hydrate/generation/RadialHydration.h>
#include <io/pdb/PDBStructure.h>
#include <rigidbody/BodySplitter.h>
#include <settings/All.h>
#include <utility/Random.h>
#include <utility/Utility.h>

#include <support/temp_file.h>

#include <cmath>
#include <functional>
#include <iostream>
#include <string>
#include <vector>

using namespace ausaxs;
using namespace data;
using std::cout, std::endl;

struct fixture {
    fixture() {
        settings::molecule::implicit_hydrogens = false;
    }

    AtomFF a1 = AtomFF({-1, -1, -1}, form_factor::form_factor_t::C);
    AtomFF a2 = AtomFF({-1,  1, -1}, form_factor::form_factor_t::C);
    AtomFF a3 = AtomFF({ 1, -1, -1}, form_factor::form_factor_t::C);
    AtomFF a4 = AtomFF({ 1,  1, -1}, form_factor::form_factor_t::C);
    AtomFF a5 = AtomFF({-1, -1,  1}, form_factor::form_factor_t::C);
    AtomFF a6 = AtomFF({-1,  1,  1}, form_factor::form_factor_t::C);
    AtomFF a7 = AtomFF({ 1, -1,  1}, form_factor::form_factor_t::C);
    AtomFF a8 = AtomFF({ 1,  1,  1}, form_factor::form_factor_t::C);
    
    Water w1 = Water({-1, -1, -1});
    Water w2 = Water({-1,  1, -1});

    std::vector<AtomFF> b1 = {a1, a2};
    std::vector<AtomFF> b2 = {a3, a4};
    std::vector<AtomFF> b3 = {a5, a6};
    std::vector<AtomFF> b4 = {a7, a8};
    std::vector<Body> bodies = {Body(b1, std::vector{w1, w2}), Body(b2), Body(b3), Body(b4)};
};

TEST_CASE_METHOD(fixture, "Molecule::Molecule") {
    settings::general::verbose = false;

    SECTION("vector<Body>&&") {
        Molecule protein(std::move(bodies));
        REQUIRE(protein.size_body() == 4);
        CHECK(protein.get_body(0).size_atom() == 2);
        CHECK(protein.get_body(1).size_atom() == 2);
        CHECK(protein.get_body(2).size_atom() == 2);
        CHECK(protein.get_body(3).size_atom() == 2);
    }

    SECTION("vector<string>&") {
        std::vector<std::string> files = {"tests/files/2epe.pdb", "tests/files/2epe.pdb"};
        Molecule protein(files);
        Body body("tests/files/2epe.pdb"); // compare with body constructor

        REQUIRE(protein.size_body() == 2);
        CHECK(protein.size_atom() == 2002);
        CHECK(protein.size_water() == 96);
        CHECK(protein.get_body(0).equals_content(protein.get_body(1)));
        CHECK(protein.get_body(0).equals_content(body));
    }

    SECTION("ExistingFile&") {
        SECTION("fake data") {
            std::string content =
                "ATOM      1  CB  ARG A 129         2.1     3.2     4.3  0.50 42.04           C \n"
                "ATOM      2  CB  ARG A 129         3.2     4.3     5.4  0.50 42.04           C \n"
                "TER       3      ARG A 129                                                     \n"
                "HETATM    4  O   HOH A 130      30.117  29.049  34.879  0.94 34.19           O \n"
                "HETATM    5  O   HOH A 131      31.117  30.049  35.879  0.94 34.19           O \n";
            test::TempFile path(".pdb", content);

            // check PDB io
            Molecule protein(path);

            REQUIRE(protein.size_atom() == 2);
            auto atoms = protein.get_atoms();
            CHECK(atoms[0].coordinates().x() == 2.1);
            CHECK(atoms[0].coordinates().y() == 3.2);
            CHECK(atoms[0].coordinates().z() == 4.3);
            CHECK(atoms[0].form_factor_type() == form_factor::form_factor_t::C);
            CHECK(atoms[0].weight() == constants::charge::get_ff_charge(atoms[0].form_factor_type())); // the occupancy does not enter the weight

            REQUIRE(protein.size_water() == 2);
            auto waters = protein.get_waters();
            CHECK(waters[0].coordinates().x() == 30.117);
            CHECK(waters[0].coordinates().y() == 29.049);
            CHECK(waters[0].coordinates().z() == 34.879);
            CHECK(waters[0].weight() == constants::charge::get_ff_charge(waters[0].form_factor_type()));
        }

        SECTION("real data") {
            io::ExistingFile file("tests/files/2epe.pdb");
            Molecule protein(file);
            Body body("tests/files/2epe.pdb"); // compare with body constructor

            REQUIRE(protein.size_body() == 1);
            CHECK(protein.size_atom() == 1001);
            CHECK(protein.size_water() == 48);
            CHECK(protein.get_body(0).equals_content(body));
        }
    }

    SECTION("vector<Body>&") {
        Molecule protein(bodies);
        REQUIRE(protein.size_body() == 4);
        CHECK(protein.get_body(0).size_atom() == 2);
        CHECK(protein.get_body(1).size_atom() == 2);
        CHECK(protein.get_body(2).size_atom() == 2);
        CHECK(protein.get_body(3).size_atom() == 2);
        REQUIRE(protein.size_water() == 2);
        auto waters = protein.get_waters();
        CHECK(waters[0] == w1);
        CHECK(waters[1] == w2);
    }

    SECTION("vector<Body>&") {
        Molecule protein(bodies);
        REQUIRE(protein.size_body() == 4);
        CHECK(protein.get_body(0).size_atom() == 2);
        CHECK(protein.get_body(1).size_atom() == 2);
        CHECK(protein.get_body(2).size_atom() == 2);
        CHECK(protein.get_body(3).size_atom() == 2);
    }
}

TEST_CASE("Molecule::get_Rg") {
    // tests without effective charge are compared against the electron Rg from CRYSOL
    settings::general::verbose = false;
    settings::molecule::implicit_hydrogens = false;

    SECTION("2epe") {
        Molecule protein("tests/files/2epe.pdb");
        REQUIRE_THAT(protein.get_Rg(), Catch::Matchers::WithinAbs(13.89, 0.01));
    }

    SECTION("6lyz") {
        Molecule protein("tests/files/6lyz.pdb");
        REQUIRE_THAT(protein.get_Rg(), Catch::Matchers::WithinAbs(13.99, 0.01));
    }

    SECTION("LAR1-2") {
        Molecule protein("tests/files/LAR1-2.pdb");
        REQUIRE_THAT(protein.get_Rg(), Catch::Matchers::WithinAbs(28.91, 0.02));
    }

    settings::molecule::allow_unknown_atoms = true;
    SECTION("SASDJQ4") {
        Molecule protein("tests/files/SASDJQ4.pdb");
        REQUIRE_THAT(protein.get_Rg(), Catch::Matchers::WithinAbs(28.08, 0.02));
    }
}

TEST_CASE("Molecule::simulate_dataset") {
    settings::axes::qmax = 0.4;
    settings::general::verbose = false;
    settings::em::sample_frequency = 2;

    // the dataset is generated by drawing random noise, so chi2/dof is itself a random variable with
    // sigma = sqrt(2/dof) ~ 0.16 here. the tolerance below is only ~3 sigma wide, so an unseeded run
    // fails roughly once every 350 times. fix the seed to make the outcome deterministic instead.
    random::set_seed(69);

    Molecule protein("tests/files/2epe.pdb");

    settings::fit::fit_hydration = false;

    SimpleDataset data = protein.simulate_dataset();
    fitter::SmartFitter fitter(data, protein.get_histogram());
    auto res = fitter.fit();
    REQUIRE_THAT(res->fval/res->dof, Catch::Matchers::WithinAbs(1., 0.5));
}

TEST_CASE_METHOD(fixture, "Molecule::get_cm") {
    Molecule protein(bodies);
    protein.translate({1, 2, 3});
    protein.center();
    Vector3<double> cm = protein.get_cm();
    REQUIRE(cm == Vector3<double>{0, 0, 0});
}

// TEST_CASE_METHOD(fixture, "Molecule::get_volume", "[broken]") {
//     // broken since it was supposed to use the old protein.get_volume_acids() method
//     // since the protein does not consist of a complete amino acid, the volume is not correct
//     // TODO: create a protein containing a full amino acid and check if the volume is roughly correct
//     Molecule protein(bodies);
//     REQUIRE_THAT(protein.get_volume_grid(), Catch::Matchers::WithinRel(4*constants::volume::amino_acids.get("LYS")));
// }

TEST_CASE_METHOD(fixture, "Molecule::get_histogram") {
    settings::exv::exv_method = settings::exv::ExvMethod::None; // the expected histograms use the unmodified atomic weights
    settings::general::verbose = false;

    SECTION("delegated to HistogramManager") {
        Molecule protein(bodies);
        REQUIRE(compare_hist(protein.get_histogram()->get_weighted_counts(), protein.get_histogram_manager()->calculate()->get_weighted_counts()));
    }
 
    SECTION("compare_debye") {
        std::vector<AtomFF> atoms = {
            AtomFF({-1, -1, -1}, form_factor::form_factor_t::C), AtomFF({-1, 1, -1}, form_factor::form_factor_t::C),
            AtomFF({ 1, -1, -1}, form_factor::form_factor_t::C), AtomFF({ 1, 1, -1}, form_factor::form_factor_t::C),
            AtomFF({-1, -1,  1}, form_factor::form_factor_t::C), AtomFF({-1, 1,  1}, form_factor::form_factor_t::C),
            AtomFF({ 1, -1,  1}, form_factor::form_factor_t::C), AtomFF({ 1, 1,  1}, form_factor::form_factor_t::C)
        };
        Molecule protein({Body{atoms}});

        std::vector<double> I_dumb = hist::exact_debye_transform(protein, constants::axes::q_axis.as_vector());
        std::vector<double> I_smart = protein.get_histogram()->debye_transform().get_intensity();

        for (int i = 0; i < 8; i++) {
            if (!utility::approx(I_dumb[i], I_smart[i], 1e-1)) {
                cout << "Failed on index " << i << ". Values: " << I_dumb[i] << ", " << I_smart[i] << endl;
                REQUIRE(false);
            }
        }
        SUCCEED();
    }

    SECTION("compare_debye_real") {
        Molecule protein("tests/files/2epe.pdb");
        protein.clear_hydration();

        std::vector<double> I_dumb = hist::exact_debye_transform(protein, constants::axes::q_axis.as_vector());
        std::vector<double> I_smart = protein.get_histogram()->debye_transform().get_intensity();

        for (int i = 0; i < 8; i++) {
            if (!utility::approx(I_dumb[i], I_smart[i], 1e-3, 0.05)) {
                cout << "Failed on index " << i << ". Values: " << I_dumb[i] << ", " << I_smart[i] << endl;
                REQUIRE(false);
            }
        }
        SUCCEED();
    }
}

TEST_CASE_METHOD(fixture, "Molecule::get_total_histogram") {
    Molecule protein(bodies);
    REQUIRE(compare_hist(protein.get_histogram()->get_weighted_counts(), protein.get_histogram_manager()->calculate_all()->get_weighted_counts()));
    // REQUIRE(protein.get_histogram() == protein.get_histogram_manager()->calculate_all());
}

TEST_CASE("Molecule::save") {
    settings::general::verbose = false;
    settings::molecule::implicit_hydrogens = false;

    Molecule protein("tests/files/2epe.pdb");
    test::TempFile path(".pdb");
    protein.save(path);
    Molecule protein2(path);
    auto atoms1 = protein.get_atoms();
    auto atoms2 = protein2.get_atoms();
    REQUIRE(atoms1.size() == atoms2.size());

    // we have to manually compare the data since saving & loading will necessarily round the doubles
    for (int i = 0; i < static_cast<int>(atoms1.size()); ++i) {
        bool ok = true;
        auto& a1 = atoms1[i];
        auto& a2 = atoms2[i];
        if (
            1e-3 < std::abs(a1.coordinates().x() - a2.coordinates().x()) + 
            std::abs(a1.coordinates().y() - a2.coordinates().y()) + 
            std::abs(a1.coordinates().z() - a2.coordinates().z())
        ) {ok = false;}
        if (a1.form_factor_type() != a2.form_factor_type()) {ok = false;}
        REQUIRE(ok);
    }
}

TEST_CASE_METHOD(fixture, "Molecule::generate_new_hydration") {
    settings::general::verbose = false;
    settings::grid::scaling = 0.25;
    hydrate::RadialHydration::set_noise_generator([] () {return Vector3<double>{0, 0, 0};});

    SECTION("generates new waters") {
        // the molecule is really small, so we have to make sure there's enough space for the waters
        settings::grid::scaling = 5;
        Molecule protein(bodies);
        protein.generate_new_hydration();
        REQUIRE(protein.size_water() != 0);
    }

    // we want to check that the hydration shells are consistent for fitting purposes
    SECTION("consistent hydration generation") {
        settings::fit::fit_hydration = false;

        Molecule protein("tests/files/2epe.pdb");
        fitter::SmartFitter fitter(SimpleDataset{"tests/files/2epe.dat"}, protein.get_histogram());

        protein.generate_new_hydration();
        double chi2 = fitter.fit()->fval;

        for (int i = 0; i < 10; i++) {
            protein.generate_new_hydration();
            double _chi2 = fitter.fit()->fval;
            REQUIRE_THAT(chi2, Catch::Matchers::WithinRel(_chi2));
        }
    }
}

TEST_CASE("Molecule::get_volume_grid") {
    settings::general::verbose = false;
    Molecule protein("tests/files/2epe.pdb");
    REQUIRE(protein.get_volume_grid() == protein.get_grid()->get_volume());
}

// TEST_CASE("Molecule::get_volume_calpha") {    
//     CHECK(false);
// }

TEST_CASE("Molecule::get_molar_mass") {
    settings::general::verbose = false;
    Molecule protein("tests/files/2epe.pdb");

    // 1 Da is 1 g/mol, so the molar mass in g/mol must match the summed atomic mass in Da.
    REQUIRE_THAT(protein.get_molar_mass(), Catch::Matchers::WithinRel(protein.get_absolute_mass(), 1e-5));

    // absolute anchor: 2epe is a ~14 kDa protein. This catches a unit slip by orders of
    REQUIRE(1e3 < protein.get_molar_mass());
    REQUIRE(protein.get_molar_mass() < 1e5);
}

TEST_CASE("Molecule::get_absolute_mass") {
    settings::general::verbose = false;
    Molecule protein("tests/files/2epe.pdb");
    double sum = 0;
    for (auto& atom : protein.get_atoms()) {
        sum += constants::mass::get_mass(atom.form_factor_type());
    }
    sum += protein.size_water()*constants::mass::get_mass(ausaxs::data::Water::form_factor_type());
    REQUIRE_THAT(protein.get_absolute_mass(), Catch::Matchers::WithinRel(sum, 1e-12));
}

TEST_CASE("Molecule::get_total_atomic_charge") {
    settings::general::verbose = false;
    Molecule protein("tests/files/2epe.pdb");
    double sum = 0;
    for (auto& atom : protein.get_atoms()) {
        sum += atom.weight();
    }
    REQUIRE_THAT(protein.get_total_atomic_charge(), Catch::Matchers::WithinRel(sum, 1e-9));
}

TEST_CASE("Molecule::get_excess_charge_density") {
    settings::general::verbose = false;
    Molecule protein("tests/files/2epe.pdb");
    REQUIRE_THAT(
        protein.get_excess_charge_density(), 
        Catch::Matchers::WithinAbs(
            (protein.get_total_atomic_charge() - constants::charge::density::water*protein.get_volume_grid())/protein.get_volume_grid(), 
            1e-6
        )
    );
}

TEST_CASE("Molecule::get_excess_mass_density") {
    settings::general::verbose = false;
    settings::molecule::implicit_hydrogens = true;      // do not inherit the override from get_Rg above
    settings::molecule::allow_unknown_atoms = true;     // SASDJQ4 carries a few

    std::string file = GENERATE(
        "tests/files/2epe.pdb",
        "tests/files/6lyz.pdb",
        "tests/files/168l.pdb",
        "tests/files/LAR1-2.pdb",
        "tests/files/SASDJQ4.pdb",
        "tests/files/SASDJG5.pdb"
    );
    INFO("structure: " << file);
    Molecule protein{io::ExistingFile(file)};

    // hydrate first: the grid volume is dry, so a shell is what makes the dry/hydrated
    // distinction visible. Using the hydrated mass below would give 1.78-2.05 g/cm^3.
    protein.generate_new_hydration();
    double V = protein.get_volume_grid();
    REQUIRE(protein.size_water() != 0);

    auto to_gcm3 = [] (double rho_Da_A3) {return rho_Da_A3*constants::unit::external::gm/constants::unit::external::mL;};

    // definition: the mass must be dry to match the volume
    double m_water = constants::mass::density::water*V;
    REQUIRE_THAT(
        protein.get_excess_mass_density(),
        Catch::Matchers::WithinAbs((protein.get_absolute_mass(false) - m_water)/V, 1e-6)
    );

    // physics: every structure here is a folded protein, so its mass density - this is the
    // RhoM printed by the CLI - must land near the canonical 1.35-1.40 g/cm^3 ...
    CHECK_THAT(to_gcm3(protein.get_absolute_mass(false)/V), Catch::Matchers::WithinAbs(1.39, 0.05));

    // ... and the excess over water (0.998 g/cm^3) correspondingly near 0.39
    CHECK_THAT(to_gcm3(protein.get_excess_mass_density()), Catch::Matchers::WithinAbs(0.39, 0.05));

    // the shell contributes mass only when asked to
    CHECK(protein.get_absolute_mass(true) > protein.get_absolute_mass(false));
}

TEST_CASE("Molecule::get_excess_charge") {
    settings::general::verbose = false;
    Molecule protein("tests/files/2epe.pdb");
    REQUIRE_THAT(
        protein.get_excess_charge(),
        Catch::Matchers::WithinAbs(
            protein.get_total_atomic_charge() - protein.get_volume_grid()*constants::charge::density::water,
            1e-6
        )
    );
}

TEST_CASE_METHOD(fixture, "Molecule::get_grid") {
    Molecule protein(bodies);
    // we just want to test that the grid is created by default
    REQUIRE(protein.get_grid() != nullptr);
}

TEST_CASE_METHOD(fixture, "Molecule::set_grid") {
    Molecule protein(bodies);
    test::ExactGrid grid(Limit3D(0, 1, 0, 1, 0, 1));
    auto grid_dup = grid;
    protein.set_grid(std::move(grid_dup));
    REQUIRE(*protein.get_grid() == grid);
}

TEST_CASE_METHOD(fixture, "Molecule::clear_hydration") {
    Molecule protein2(bodies);
    protein2.get_body(0).set_hydration(hydrate::Hydration::create(std::vector{w1, w2}));
    REQUIRE(protein2.size_water() != 0);
    protein2.clear_hydration();
    REQUIRE(protein2.size_water() == 0);
}

TEST_CASE_METHOD(fixture, "Molecule::center") {
    Molecule protein(bodies);
    protein.translate({1, 2, 3});
    protein.center();
    REQUIRE(protein.get_cm() == Vector3<double>{0, 0, 0});

    protein.translate(Vector3<double>{1, 1, 1});
    REQUIRE(protein.get_cm() == Vector3<double>{1, 1, 1});
    
    protein.center();
    REQUIRE(protein.get_cm() == Vector3<double>{0, 0, 0});
}

TEST_CASE_METHOD(fixture, "Molecule::get_body") {
    Molecule protein(bodies);
    REQUIRE(protein.get_body(0) == protein.get_bodies()[0]);
    REQUIRE(protein.get_body(1) == protein.get_bodies()[1]);
    REQUIRE(protein.get_body(2) == protein.get_bodies()[2]);
    REQUIRE(protein.get_body(3) == protein.get_bodies()[3]);
}

TEST_CASE_METHOD(fixture, "Molecule::get_bodies") {
    Molecule protein(bodies);
    REQUIRE(protein.get_bodies() == bodies);
}

TEST_CASE_METHOD(fixture, "Molecule::get_atoms") {
    Molecule protein(bodies);
    REQUIRE(protein.get_atoms() == std::vector<AtomFF>{a1, a2, a3, a4, a5, a6, a7, a8});
}

TEST_CASE_METHOD(fixture, "Molecule::get_waters") {
    Molecule protein2(bodies);
    REQUIRE(protein2.get_waters() == std::vector<Water>{w1, w2});
}

TEST_CASE_METHOD(fixture, "Molecule::get_water") {
    Molecule protein2(bodies);
    auto waters = protein2.get_waters();
    REQUIRE(waters[0] == w1);
    REQUIRE(waters[1] == w2);
}

TEST_CASE_METHOD(fixture, "Molecule::create_grid") {
    Molecule protein(bodies);
    protein.clear_grid();
    auto* grid = protein.get_grid();
    protein.create_grid();
    REQUIRE(protein.get_grid() != grid);
}

// the Molecule is not notified of symmetries added through its bodies, so the only thing standing between it and a silently
// corrupted grid is noticing that the atom count no longer matches
static auto add_symmetry_copy = [] (Molecule& protein) {
    protein.get_body(0).symmetry().add(std::make_unique<symmetry::CyclicSymmetry>(
        Vector3<double>{0, 0, 0}, Vector3<double>{30, 0, 0}, Vector3<double>{0, 0, 1}, 0, 1
    ));
};

TEST_CASE_METHOD(fixture, "Molecule::get_grid: a grid built before a symmetry was added is discarded") {
    Molecule protein({Body{std::vector{a1, a2, a3, a4, a5, a6, a7, a8}}});
    REQUIRE(protein.get_grid()->a_members.size() == 8);

    add_symmetry_copy(protein);
    CHECK(protein.get_grid()->a_members.size() == 16);
}

TEST_CASE_METHOD(fixture, "Molecule::get_volume_grid: a grid built before a symmetry was added is discarded") {
    Molecule protein({Body{std::vector{a1, a2, a3, a4, a5, a6, a7, a8}}});
    double volume = protein.get_volume_grid();

    // every grid accessor has to route through get_grid(), or it reads the grid the staleness check was supposed to discard.
    // nothing may touch the grid between here and the check below, or the rebuild happens behind its back.
    add_symmetry_copy(protein);
    CHECK(volume < protein.get_volume_grid());
}

TEST_CASE_METHOD(fixture, "Molecule::operator=: moving a Molecule keeps its grid") {
    Molecule src({Body{std::vector{a1, a2, a3, a4, a5, a6, a7, a8}}});

    // an oversized grid, as installed by SmartProteinManager and the --exv-ref path, is not reproducible from the bodies alone
    src.set_grid(std::make_unique<test::ExactGrid>(Limit3D(-500, 500, -500, 500, -500, 500)));
    for (const auto& body : src.get_bodies()) {src.get_grid()->add(body);}
    auto axes = src.get_grid()->get_axes();
    REQUIRE(axes.x.min < -400);

    Molecule dst;
    dst = std::move(src);
    CHECK(dst.get_grid()->get_axes().x.min == axes.x.min);
    CHECK(dst.get_grid()->a_members.size() == 8);
}

// operator= takes the bodies and the grid from the source, but phm is the destination's own
// leftover, still bound to the destination's old bodies. initialize() must always discard it.
TEST_CASE_METHOD(fixture, "Molecule::operator=: moving a Molecule discards its histogram manager") {
    Molecule dst({Body{std::vector{a1, a2}}, Body{std::vector{a3, a4}}});
    dst.set_histogram_manager(settings::hist::HistogramManagerChoice::PartialHistogramManagerMT);
    REQUIRE(!dst.get_histogram()->get_weighted_counts().empty());       // force the manager into existence

    Molecule src(bodies);                                               // four bodies, eight atoms
    REQUIRE(src.size_body() == 4);
    dst = std::move(src);

    Molecule ref(bodies);
    ref.set_histogram_manager(settings::hist::HistogramManagerChoice::PartialHistogramManagerMT);
    REQUIRE(dst.size_body() == 4);
    CHECK(compare_hist(dst.get_histogram()->get_weighted_counts(), ref.get_histogram()->get_weighted_counts()));
}

TEST_CASE_METHOD(fixture, "Molecule::size_body") {
    Molecule protein(bodies);
    CHECK(protein.size_body() == 4);
}

TEST_CASE_METHOD(fixture, "Molecule::size_atom") {
    Molecule protein(bodies);
    CHECK(protein.size_atom() == 8);
}

TEST_CASE_METHOD(fixture, "Molecule::size_water") {
    Molecule protein(bodies);
    protein.clear_hydration();
    CHECK(protein.size_water() == 0);
    Molecule protein2(bodies);
    CHECK(protein2.size_water() == 2);
}

TEST_CASE_METHOD(fixture, "Molecule::get_histogram_manager") {
    Molecule protein(bodies);
    CHECK(protein.get_histogram_manager() != nullptr);
}

// TEST_CASE_METHOD(fixture, "Molecule::set_histogram_manager") {
//     Molecule protein = Molecule(bodies, {});
//     auto hm = protein.get_histogram_manager();
// }

TEST_CASE("Molecule::translate") {
    Molecule protein("tests/files/2epe.pdb");
    Vector3<double> cm = protein.get_cm();
    protein.translate(Vector3<double>{1, 1, 1});
    REQUIRE(protein.get_cm() == cm + Vector3<double>{1, 1, 1});
}

TEST_CASE("Molecule::histogram") {
    settings::exv::exv_method = settings::exv::ExvMethod::None; // the expected histograms use the unmodified atomic weights
    SECTION("multiple bodies, simple") {
        // make the protein
        std::vector<AtomFF> b1 = {AtomFF({-1, -1, -1}, form_factor::form_factor_t::C), AtomFF({-1, 1, -1}, form_factor::form_factor_t::C)};
        std::vector<AtomFF> b2 = {AtomFF({ 1, -1, -1}, form_factor::form_factor_t::C), AtomFF({ 1, 1, -1}, form_factor::form_factor_t::C)};
        std::vector<AtomFF> b3 = {AtomFF({-1, -1,  1}, form_factor::form_factor_t::C), AtomFF({-1, 1,  1}, form_factor::form_factor_t::C)};
        std::vector<AtomFF> b4 = {AtomFF({ 1, -1,  1}, form_factor::form_factor_t::C), AtomFF({ 1, 1,  1}, form_factor::form_factor_t::C)};
        std::vector<Body> ap = {Body(b1), Body(b2), Body(b3), Body(b4)};
        Molecule many(ap);

        // make the body
        std::vector<AtomFF> ab = {
            AtomFF({-1, -1, -1}, form_factor::form_factor_t::C), AtomFF({-1, 1, -1}, form_factor::form_factor_t::C),
            AtomFF({ 1, -1, -1}, form_factor::form_factor_t::C), AtomFF({ 1, 1, -1}, form_factor::form_factor_t::C),
            AtomFF({-1, -1,  1}, form_factor::form_factor_t::C), AtomFF({-1, 1,  1}, form_factor::form_factor_t::C),
            AtomFF({ 1, -1,  1}, form_factor::form_factor_t::C), AtomFF({ 1, 1,  1}, form_factor::form_factor_t::C)
        };
        Molecule one({Body{ab}});

        // create some water molecules
        std::vector<Water> ws(10);
        for (int i = 0; i < static_cast<int>(ws.size()); i++) {
            ws[i] = Water(Vector3<double>(i, i, i));
        }

        many.get_waters() = ws;
        one.get_waters() = ws;

        // we now have a protein consisting of three bodies with the exact same contents as a single body.
        // the idea is now to compare the ScatteringHistogram output from their distance calculations, since it
        // is far easier to do for the single body. 
        auto d_m = many.get_histogram();
        auto d_o = one.get_histogram();

        // direct access to the histogram data (only p is defined)
        const std::vector<double>& p_m = d_m->get_weighted_counts();
        const std::vector<double>& p_o = d_o->get_weighted_counts();

        // compare each entry
        for (int i = 0; i < static_cast<int>(p_o.size()); i++) {
            if (!utility::approx(p_o[i], p_m[i])) {
                cout << "Failed on index " << i << ". Values: " << p_m[i] << ", " << p_o[i] << endl;
                REQUIRE(false);
            }
        }
        REQUIRE(true);
    }

    SECTION("multiple bodies, real input") {
        Body body("tests/files/2epe.pdb");
        
        // We iterate through the protein data from the body, and split it into multiple pieces of size 100.  
        std::vector<Body> patoms;           // vector containing the pieces we split it into
        std::vector<AtomFF> p_current(100); // vector containing the current piece
        int index = 0;             // current index in p_current
        for (int i = 0; i < static_cast<int>(body.get_atoms().size()); i++) {
            p_current[index] = body.get_atom(i);
            index++;
            if (index == 100) { // if index is 100, reset to 0
                patoms.emplace_back(p_current);
                index = 0;
            }
        }

        // add the final few atoms to our list
        if (index != 0) {
            p_current.resize(index);
            patoms.emplace_back(p_current);
        }

        // create the atom, and perform a sanity check on our extracted list
        Molecule protein(patoms);
        std::vector<AtomFF> protein_atoms = protein.get_atoms();
        const std::vector<AtomFF>& body_atoms = body.get_atoms();

        // sizes must be equal. this also serves as a separate consistency check on the body generation. 
        if (protein_atoms.size() != body_atoms.size()) {
            cout << "Sizes " << protein_atoms.size() << " and " << body_atoms.size() << " should be equal. " << endl;
            REQUIRE(false);
        }

        // stronger consistency check - we check that all atoms are equal, and appear in the exact same order
        for (int i = 0; i < static_cast<int>(protein_atoms.size()); i++) {
            if (protein_atoms[i] != body_atoms[i]) {
                cout << "Comparison failed on index " << i << endl;
                cout << protein_atoms[i].coordinates() << endl;
                cout << body_atoms[i].coordinates() << endl;
                REQUIRE(false);
            }
        }

        // generate a hydration layer for the protein, and copy it over to the body
        protein.generate_new_hydration();

        // generate the distance histograms
        auto d_p = protein.get_histogram();
        auto d_b = hist::HistogramManager<false>(&protein).calculate_all();

        // direct access to the histogram data (only p is defined)
        const std::vector<double>& p = d_p->get_weighted_counts();
        const std::vector<double>& b_tot = d_b->get_weighted_counts();

        // compare each entry
        for (int i = 0; i < static_cast<int>(b_tot.size()); i++) {
            if (!utility::approx(p[i], b_tot[i])) {
                cout << "Failed on index " << i << ". Values: " << p[i] << ", " << b_tot[i] << endl;
                REQUIRE(false);
            }
        }
        REQUIRE(true);
    }

    SECTION("equivalent to old approach") {
        // the atoms sit on the edges of the old approach's 1 Å grid over [-2, 2], which a wider cell does not reach
        settings::grid::cell_width = 1;
        std::vector<AtomFF> atoms = {
            AtomFF({-1, -1, -1}, form_factor::form_factor_t::C), AtomFF({-1, 1, -1}, form_factor::form_factor_t::C),
            AtomFF({ 1, -1, -1}, form_factor::form_factor_t::C), AtomFF({ 1, 1, -1}, form_factor::form_factor_t::C),
            AtomFF({-1, -1,  1}, form_factor::form_factor_t::C), AtomFF({-1, 1,  1}, form_factor::form_factor_t::C),
            AtomFF({ 1, -1,  1}, form_factor::form_factor_t::C), AtomFF({ 1, 1,  1}, form_factor::form_factor_t::C)
        };

        // new auto-scaling approach
        Molecule protein1({Body{atoms}});
        protein1.set_grid(grid::Grid(atoms));

        // old approach
        Molecule protein2({Body{atoms}});
        {
            test::ExactGrid grid2({-2, 2, -2, 2, -2, 2}); 
            grid2.add(Body{atoms});
            protein2.set_grid(std::move(grid2));
        }

        // generate the distance histograms
        auto h1 = protein1.get_histogram();
        auto h2 = protein2.get_histogram();

        // direct access to the histogram data (only p is defined)
        const std::vector<double>& p1 = h1->get_weighted_counts();
        const std::vector<double>& p2 = h2->get_weighted_counts();

        // compare each entry
        for (int i = 0; i < static_cast<int>(p1.size()); i++) {
            if (!utility::approx(p1[i], p2[i])) {
                cout << "Failed on index " << i << ". Values: " << p1[i] << ", " << p2[i] << endl;
                REQUIRE(false);
            }
        }
        REQUIRE(true);
    }
}

#include <data/state/BoundSignaller.h>
#include <data/state/StateManager.h>
#include <data/state/UnboundSignaller.h>
#include <hist/histogram_manager/IPartialHistogramManager.h>
TEST_CASE_METHOD(fixture, "Molecule::bind_body_signallers") {
    settings::general::verbose = false;

    Molecule protein(bodies);
    protein.set_histogram_manager(settings::hist::HistogramManagerChoice::PartialHistogramManager);

    SECTION("at construction") {
        auto& bodies = protein.get_bodies();
        REQUIRE(bodies.size() == 4);
        auto* manager = static_cast<hist::IPartialHistogramManager*>(protein.get_histogram_manager())->get_state_manager();
        for (int i = 0; i < static_cast<int>(bodies.size()); ++i) {
            CHECK(std::dynamic_pointer_cast<signaller::BoundSignaller>(bodies[i].get_signaller()) != nullptr);
            CHECK(manager->get_probe(i) == bodies[i].get_signaller());
        }

        manager->reset_to_false();
        for (int i = 0; i < static_cast<int>(bodies.size()); ++i) {
            bodies[i].get_signaller()->modified_external();
            CHECK(manager->is_externally_modified(i));
        }
    }

    SECTION("after construction") {
        auto& bodies = protein.get_bodies();
        REQUIRE(bodies.size() == 4);
        protein.set_histogram_manager(settings::hist::HistogramManagerChoice::PartialHistogramManager);
        auto* manager = static_cast<hist::IPartialHistogramManager*>(protein.get_histogram_manager())->get_state_manager();

        for (int i = 0; i < static_cast<int>(bodies.size()); ++i) {
            CHECK(std::dynamic_pointer_cast<signaller::BoundSignaller>(bodies[i].get_signaller()) != nullptr);
            CHECK(manager->get_probe(i) == bodies[i].get_signaller());
        }
    }

    SECTION("after reset") {
        (void) protein.get_histogram();
        protein.reset_histogram_manager();
        for (const auto& body : protein.get_bodies()) {
            CHECK(std::dynamic_pointer_cast<signaller::UnboundSignaller>(body.get_signaller()) != nullptr);
        }
    }
}

TEST_CASE_METHOD(fixture, "Molecule::signal_modified_hydration_layer") {
    Molecule protein(bodies);
    protein.set_histogram_manager(settings::hist::HistogramManagerChoice::PartialHistogramManager);
    auto* manager = static_cast<hist::IPartialHistogramManager*>(protein.get_histogram_manager())->get_state_manager();
    manager->reset_to_false();
    REQUIRE(manager->is_modified_hydration() == false);

    protein.signal_modified_hydration_layer();
    REQUIRE(manager->is_modified_hydration() == true);
}

TEST_CASE("Molecule: implicit hydrogens") {
    auto generate_molecule = [] () {
        std::vector<io::pdb::PDBAtom> a = {
            io::pdb::PDBAtom(1, "N",  "", "LYS", 'A', 1, "", Vector3<double>(0, 0, 0), 1, 0, constants::atom_t::N, "0"),
            io::pdb::PDBAtom(2, "CA", "", "LYS", 'A', 1, "", Vector3<double>(0, 0, 0), 1, 0, constants::atom_t::C, "0"),
            io::pdb::PDBAtom(3, "C",  "", "LYS", 'A', 1, "", Vector3<double>(0, 0, 0), 1, 0, constants::atom_t::C, "0"),
            io::pdb::PDBAtom(4, "O",  "", "LYS", 'A', 1, "", Vector3<double>(0, 0, 0), 1, 0, constants::atom_t::O, "0"),
            io::pdb::PDBAtom(5, "CB", "", "LYS", 'A', 1, "", Vector3<double>(0, 0, 0), 1, 0, constants::atom_t::C, "0"),
            io::pdb::PDBAtom(6, "CG", "", "LYS", 'A', 1, "", Vector3<double>(0, 0, 0), 1, 0, constants::atom_t::C, "0"),
            io::pdb::PDBAtom(7, "CD", "", "LYS", 'A', 1, "", Vector3<double>(0, 0, 0), 1, 0, constants::atom_t::C, "0"),
            io::pdb::PDBAtom(8, "CE", "", "LYS", 'A', 1, "", Vector3<double>(0, 0, 0), 1, 0, constants::atom_t::C, "0"),
            io::pdb::PDBAtom(9, "NZ", "", "LYS", 'A', 1, "", Vector3<double>(0, 0, 0), 1, 0, constants::atom_t::N, "0"),
        };
        return io::pdb::PDBStructure({a, {}});
    };

    SECTION("enabled") {
        settings::molecule::implicit_hydrogens = true;
        auto file = generate_molecule();
        Molecule protein({Body(file)});
        auto atoms = protein.get_atoms();

        // Weight is I0 of the grouped form factor, which already includes its hydrogens
        CHECK_THAT(atoms[0].weight(), Catch::Matchers::WithinRel(constants::charge::get_ff_charge(atoms[0].form_factor_type()), 1e-12));
        CHECK(atoms[0].form_factor_type() == form_factor::form_factor_t::NH3); // the N-terminus

        CHECK_THAT(atoms[1].weight(), Catch::Matchers::WithinRel(constants::charge::get_ff_charge(atoms[1].form_factor_type()), 1e-12));
        CHECK(atoms[1].form_factor_type() == form_factor::form_factor_t::CH);

        CHECK_THAT(atoms[2].weight(), Catch::Matchers::WithinRel(constants::charge::get_ff_charge(atoms[2].form_factor_type()) + 0, 1e-12));
        CHECK(atoms[2].form_factor_type() == form_factor::form_factor_t::C);

        CHECK_THAT(atoms[3].weight(), Catch::Matchers::WithinRel(constants::charge::get_ff_charge(atoms[3].form_factor_type()) + 0, 1e-12));
        CHECK(atoms[3].form_factor_type() == form_factor::form_factor_t::O);

        CHECK_THAT(atoms[4].weight(), Catch::Matchers::WithinRel(constants::charge::get_ff_charge(atoms[4].form_factor_type()), 1e-12));
        CHECK(atoms[4].form_factor_type() == form_factor::form_factor_t::CH2);

        CHECK_THAT(atoms[5].weight(), Catch::Matchers::WithinRel(constants::charge::get_ff_charge(atoms[5].form_factor_type()), 1e-12));
        CHECK(atoms[5].form_factor_type() == form_factor::form_factor_t::CH2);

        CHECK_THAT(atoms[6].weight(), Catch::Matchers::WithinRel(constants::charge::get_ff_charge(atoms[6].form_factor_type()), 1e-12));
        CHECK(atoms[6].form_factor_type() == form_factor::form_factor_t::CH2);

        CHECK_THAT(atoms[7].weight(), Catch::Matchers::WithinRel(constants::charge::get_ff_charge(atoms[7].form_factor_type()), 1e-12));
        CHECK(atoms[7].form_factor_type() == form_factor::form_factor_t::CH2);

        CHECK_THAT(atoms[8].weight(), Catch::Matchers::WithinRel(constants::charge::get_ff_charge(atoms[8].form_factor_type()), 1e-12));
        CHECK(atoms[8].form_factor_type() == form_factor::form_factor_t::NH3);
    }

    SECTION("disabled") {
        settings::molecule::implicit_hydrogens = false;
        auto file = generate_molecule();
        Molecule protein({Body(file)});

        for (auto a : protein.get_atoms()) {
            CHECK_THAT(a.weight(), Catch::Matchers::WithinRel(constants::charge::get_ff_charge(a.form_factor_type()), 1e-12));
        }

        auto atoms = protein.get_atoms();
        CHECK(atoms[0].form_factor_type() == form_factor::form_factor_t::N);
        CHECK(atoms[1].form_factor_type() == form_factor::form_factor_t::C);
        CHECK(atoms[2].form_factor_type() == form_factor::form_factor_t::C);
        CHECK(atoms[3].form_factor_type() == form_factor::form_factor_t::O);
        CHECK(atoms[4].form_factor_type() == form_factor::form_factor_t::C);
        CHECK(atoms[5].form_factor_type() == form_factor::form_factor_t::C);
        CHECK(atoms[6].form_factor_type() == form_factor::form_factor_t::C);
        CHECK(atoms[7].form_factor_type() == form_factor::form_factor_t::C);
        CHECK(atoms[8].form_factor_type() == form_factor::form_factor_t::N);
    }
}

TEST_CASE("Molecule::iterate_atoms") {
    SECTION("empty") {
        Molecule molecule;
        size_t count = 0;
        for (const auto& atom : molecule.iterate_atoms()) {
            (void)atom; // to silence unused variable warning
            ++count;
        }
        REQUIRE(count == 0);
    }

    SECTION("simple") {
        std::vector<AtomFF> atoms = {
            AtomFF({-1, -1, -1}, form_factor::form_factor_t::C), AtomFF({-1, 1, -1}, form_factor::form_factor_t::NH2),
            AtomFF({ 1, -1, -1}, form_factor::form_factor_t::H), AtomFF({ 1, 1, -1}, form_factor::form_factor_t::SH),
            AtomFF({-1, -1,  1}, form_factor::form_factor_t::CH3), AtomFF({-1, 1,  1}, form_factor::form_factor_t::CH2),
            AtomFF({ 1, -1,  1}, form_factor::form_factor_t::N), AtomFF({ 1, 1,  1}, form_factor::form_factor_t::O)
        };
        Molecule molecule({Body{atoms}});

        size_t count = 0;
        for (const auto& atom : molecule.iterate_atoms()) {
            CHECK(atom == atoms[count++]);
        }
        REQUIRE(count == atoms.size());
    }

    SECTION("real system") {
        Molecule molecule("tests/files/2epe.pdb");
        auto atoms = molecule.get_atoms();
        size_t count = 0;
        for (const auto& atom : molecule.iterate_atoms()) {
            CHECK(atom == atoms[count++]);
        }
        REQUIRE(count == atoms.size());
    }

    SECTION("multiple bodies") {
        auto molecule = rigidbody::BodySplitter::split("tests/files/LAR1-2.pdb", {1, 15, 35, 55, 75, 95});
        auto atoms = molecule.get_atoms();
        size_t count = 0;
        for (const auto& atom : molecule.iterate_atoms()) {
            CHECK(atom == atoms[count++]);
        }
        REQUIRE(count == atoms.size());
    }
}

TEST_CASE("Molecule::iterate_waters") {
    SECTION("empty") {
        Molecule molecule;
        size_t count = 0;
        for (const auto& water : molecule.iterate_waters()) {
            (void)water; // to silence unused variable warning
            ++count;
        }
        REQUIRE(count == 0);
    }

    SECTION("simple") {
        std::vector<Water> waters = {
            Water(Vector3<double>(-1, -1, -1)), Water(Vector3<double>(-1, 1, -1)),
            Water(Vector3<double>(1, -1, -1)), Water(Vector3<double>(1, 1, -1)),
            Water(Vector3<double>(-1, -1, 1)), Water(Vector3<double>(-1, 1, 1)),
            Water(Vector3<double>(1, -1, 1)), Water(Vector3<double>(1, 1, 1))
        };
        Molecule molecule(std::vector{Body{{}, waters}});

        size_t count = 0;
        for (const auto& water : molecule.iterate_waters()) {
            CHECK(water == waters[count++]);
        }
        REQUIRE(count == waters.size());
    }

    SECTION("real system") {
        Molecule molecule("tests/files/2epe.pdb");
        molecule.generate_new_hydration();
        auto waters = molecule.get_waters();
        size_t count = 0;
        for (const auto& water : molecule.iterate_waters()) {
            CHECK(water == waters[count++]);
        }
        REQUIRE(count == waters.size());
    }

    SECTION("multiple bodies") {
        auto molecule = rigidbody::BodySplitter::split("tests/files/LAR1-2.pdb", {1, 15, 35, 55, 75, 95});
        molecule.generate_new_hydration();
        auto waters = molecule.get_waters();

        // assign to individual bodies
        int stride = static_cast<int>(waters.size() / molecule.size_body());
        for (int i = 0; i < molecule.size_body()-1; i++) {
            molecule.get_body(i).set_hydration(hydrate::Hydration::create(std::vector<Water>(waters.begin() + i*stride, waters.begin() + (i+1)*stride)));
        }
        // assign remainder to the last body
        molecule.get_bodies().back().set_hydration(hydrate::Hydration::create(std::vector<Water>(waters.begin() + (molecule.size_body()-1)*stride, waters.end())));

        size_t count = 0;
        for (const auto& water : molecule.iterate_waters()) {
            CHECK(water == waters[count++]);
        }
        REQUIRE(count == waters.size());
    }
}

// with weighted_bins = auto, every molecule decides for itself, and the setting stays at auto
TEST_CASE("Molecule::uses_weighted_bins") {
    settings::general::verbose = false;
    settings::molecule::implicit_hydrogens = false;
    settings::exv::exv_method = settings::exv::ExvMethod::Simple;

    SECTION("auto") {
        settings::hist::weighted_bins = settings::hist::WeightedBins::Value::Auto;
        data::Molecule disordered("tests/files/2epe.pdb");
        data::Molecule ordered("tests/files/c60.pdb");
        CHECK_FALSE(disordered.uses_weighted_bins());
        CHECK(settings::hist::weighted_bins->is_auto());
        CHECK(ordered.uses_weighted_bins());

        // in either order
        data::Molecule ordered2("tests/files/c60.pdb");
        data::Molecule disordered2("tests/files/2epe.pdb");
        CHECK(ordered2.uses_weighted_bins());
        CHECK_FALSE(disordered2.uses_weighted_bins());
        CHECK(settings::hist::weighted_bins->is_auto());
    }

    SECTION("explicit") {
        data::Molecule ordered("tests/files/c60.pdb");
        settings::hist::weighted_bins = false;
        CHECK_FALSE(ordered.uses_weighted_bins());
        settings::hist::weighted_bins = true;
        CHECK(ordered.uses_weighted_bins());
    }

    // the first calculation is kept for a disordered molecule, and redone with weighted bins for an ordered one
    SECTION("get_histogram") {
        auto profile = [] (const std::string& file) {return data::Molecule(file).get_histogram()->debye_transform().get_intensity();};
        for (auto [file, weighted] : {std::pair{"tests/files/2epe.pdb", false}, std::pair{"tests/files/c60.pdb", true}}) {
            settings::hist::weighted_bins = weighted;
            auto expected = profile(file);
            settings::hist::weighted_bins = settings::hist::WeightedBins::Value::Auto;
            auto result = profile(file);
            REQUIRE(result.size() == expected.size());
            for (int i = 0; i < static_cast<int>(result.size()); ++i) {
                REQUIRE_THAT(result[i], Catch::Matchers::WithinRel(expected[i], 1e-5));
            }
        }
    }

    SECTION("type and decision are kept") {
        settings::hist::weighted_bins = settings::hist::WeightedBins::Value::Auto;
        data::Molecule ordered("tests/files/c60.pdb");
        ordered.set_histogram_manager(settings::hist::HistogramManagerChoice::PartialHistogramManagerMT);
        CHECK(dynamic_cast<hist::PartialHistogramManagerMTBase<false, true>*>(ordered.get_histogram_manager()) != nullptr);
        (void) ordered.get_histogram();
        CHECK(dynamic_cast<hist::PartialHistogramManagerMTBase<true, true>*>(ordered.get_histogram_manager()) != nullptr);

        ordered.reset_histogram_manager();
        CHECK(dynamic_cast<hist::HistogramManagerMT<true>*>(ordered.get_histogram_manager()) != nullptr);
    }
}

// The weights are derived from the active probe when a structure is read, so a later probe change must reach them (BL-188).
TEST_CASE("Molecule: the weights follow the scattering probe") {
    settings::general::verbose = false;
    auto probe = GENERATE(settings::scattering::Radiation::XRay, settings::scattering::Radiation::Neutron);
    auto other = probe == settings::scattering::Radiation::XRay ? settings::scattering::Radiation::Neutron : settings::scattering::Radiation::XRay;

    auto weights = [] (const data::Molecule& m) {
        std::vector<double> w;
        for (const auto& a : m.iterate_atoms()) {w.emplace_back(a.weight());}
        for (const auto& a : m.iterate_waters()) {w.emplace_back(a.weight());}
        return w;
    };

    // a molecule loaded under one probe and then switched to the other ...
    random::set_seed(1);
    settings::scattering::radiation = probe;
    data::Molecule switched("tests/files/2epe.pdb");
    switched.generate_new_hydration();
    settings::scattering::radiation = other;
    [[maybe_unused]] auto refresh = switched.get_total_atomic_charge();

    // ... must be indistinguishable from one loaded under the other probe to begin with
    random::set_seed(1);
    data::Molecule loaded("tests/files/2epe.pdb");
    loaded.generate_new_hydration();

    REQUIRE(weights(switched).size() == weights(loaded).size());
    CHECK(weights(switched) == weights(loaded));
    CHECK(switched.get_total_atomic_charge() == loaded.get_total_atomic_charge());
    CHECK(compare_hist_approx(switched.get_histogram()->get_weighted_counts(), loaded.get_histogram()->get_weighted_counts()));

    // and switching back must restore the original weights exactly
    settings::scattering::radiation = probe;
    data::Molecule original("tests/files/2epe.pdb");
    random::set_seed(1);
    original.generate_new_hydration();
    refresh = switched.get_total_atomic_charge();
    CHECK(weights(switched) == weights(original));

    settings::scattering::radiation = settings::scattering::Radiation::XRay;
}

// The weights and the excluded volume depend on the solvent as well as the probe, so a later solvent change must reach them too.
TEST_CASE("Molecule: the weights and histograms follow the solvent") {
    settings::general::verbose = false;
    settings::molecule::implicit_hydrogens = true; // the exchangeable hydrogens are implicit ones
    struct Change {
        std::string name;
        settings::scattering::Radiation probe;
        std::function<void()> before, after;
    };
    auto change = GENERATE(
        Change{"D2O fraction", settings::scattering::Radiation::Neutron,
            [] {settings::scattering::neutron::set_d2o_fraction(0);},
            [] {settings::scattering::neutron::set_d2o_fraction(1);}
        },
        Change{"exchange efficiency", settings::scattering::Radiation::Neutron,
            [] {settings::scattering::neutron::set_d2o_fraction(1); settings::scattering::neutron::exchange_efficiency = 1;},
            [] {settings::scattering::neutron::set_d2o_fraction(1); settings::scattering::neutron::exchange_efficiency = 0;}
        },
        Change{"xray solvent density", settings::scattering::Radiation::XRay,
            [] {settings::scattering::xray::solvent_density = constants::charge::density::water;},
            [] {settings::scattering::xray::solvent_density = 1.1*constants::charge::density::water;}
        }
    );
    // the partial managers keep the histograms of each body between calls, with the displaced charge of the solvent built in
    bool partial = GENERATE(false, true);
    INFO(change.name << (partial ? ", partial manager" : ", full manager"));
    settings::internal_state::prefer_partial_manager = partial;
    settings::scattering::radiation = change.probe;

    auto load = [] () {
        random::set_seed(1);
        data::Molecule molecule("tests/files/2epe.pdb");
        molecule.generate_new_hydration();
        return molecule;
    };
    auto profile = [] (const data::Molecule& molecule) {return molecule.get_histogram()->debye_transform().get_intensity();};

    // a molecule created and evaluated before the change ...
    change.before();
    auto switched = load();
    auto I_before = profile(switched);
    change.after();

    // ... must be indistinguishable from one created after it
    auto loaded = load();
    auto I_loaded = profile(loaded);
    CHECK_FALSE(compare_hist(I_before, I_loaded)); // the change must matter, or this test proves nothing
    CHECK(compare_hist(profile(switched), I_loaded));
    CHECK(switched.get_total_atomic_charge() == loaded.get_total_atomic_charge());

    // and changing back must restore the original profile
    change.before();
    CHECK(compare_hist(profile(switched), I_before));

    settings::scattering::radiation = settings::scattering::Radiation::XRay;
    settings::scattering::xray::solvent_density = constants::charge::density::water;
    settings::scattering::neutron::set_d2o_fraction(1);
    settings::scattering::neutron::exchange_efficiency = 1;
    settings::internal_state::prefer_partial_manager = false;
}
