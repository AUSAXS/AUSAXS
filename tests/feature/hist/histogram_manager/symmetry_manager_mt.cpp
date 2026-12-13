#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <data/Body.h>
#include <data/Molecule.h>
#include <data/symmetry/CompositeSymmetry.h>
#include <data/symmetry/CyclicSymmetry.h>
#include <data/symmetry/DihedralSymmetry.h>
#include <data/symmetry/IcosahedralSymmetry.h>
#include <data/symmetry/OctahedralSymmetry.h>
#include <data/symmetry/PointSymmetry.h>
#include <data/symmetry/PredefinedSymmetries.h>
#include <data/symmetry/ReferenceSymmetry.h>
#include <data/symmetry/TetrahedralSymmetry.h>
#include <math/MatrixUtils.h>
#include <settings/All.h>

#include <support/hist_test_helper.h>

#include <numbers>
#include <random>

using namespace ausaxs;
using namespace ausaxs::data;

static auto make_unique_point_sym = [] (const Vector3<double>& translation, const Vector3<double>& rotation) {
    return std::make_unique<symmetry::PointSymmetry>(translation, rotation);
};

static auto test_point_symmetry = [] (settings::hist::HistogramManagerChoice choice) {
    SECTION("one body with one atom") {
        // Atom at its own cm so copy is always at atom_pos + translation, independent of rotation
        AtomFF a({0, 0, 0}, form_factor::form_factor_t::C);
        Molecule m({Body{std::vector{a}}});
        m.set_histogram_manager(choice);
        set_unity_charge(m);

        SECTION("single copy via translation") {
            m.get_body(0).symmetry().add(make_unique_point_sym({1, 0, 0}, {0, 0, 0}));
            auto h = m.get_histogram()->get_weighted_counts();
            check_hist(h, {RES(0, 2), RES(1, 2)});
        }

        SECTION("two copies via translation") {
            m.get_body(0).symmetry().add(make_unique_point_sym({1, 0, 0}, {0, 0, 0}));
            m.get_body(0).symmetry().add(make_unique_point_sym({2, 0, 0}, {0, 0, 0}));
            // atoms: {0,0,0}, {1,0,0}, {2,0,0}
            auto h = m.get_histogram()->get_weighted_counts();
            check_hist(h, {RES(0, 3), RES(1, 4), RES(2, 2)});
        }

        SECTION("three copies via translation") {
            m.get_body(0).symmetry().add(make_unique_point_sym({1, 0, 0}, {0, 0, 0}));
            m.get_body(0).symmetry().add(make_unique_point_sym({2, 0, 0}, {0, 0, 0}));
            m.get_body(0).symmetry().add(make_unique_point_sym({3, 0, 0}, {0, 0, 0}));
            // atoms: {0,0,0}, {1,0,0}, {2,0,0}, {3,0,0}
            auto h = m.get_histogram()->get_weighted_counts();
            check_hist(h, {RES(0, 4), RES(1, 6), RES(2, 4), RES(3, 2)});
        }

        SECTION("rotation only (atom at cm: copy overlaps original)") {
            // rotation={0,0,1} → Rz(1 rad); atom at cm={0,0,0}, no translation → copy lands on original
            // 2 atoms at same position: 2 self-counts + 2 cross-pair counts = 4 at bin 0
            m.get_body(0).symmetry().add(make_unique_point_sym({0, 0, 0}, {0, 0, 1}));
            auto h = m.get_histogram()->get_weighted_counts();
            check_hist(h, {RES(0, 4)});
        }

        SECTION("combined translation and rotation (explicit_structure comparison)") {
            m.get_body(0).symmetry().add(make_unique_point_sym({2, 1, 0}, {0, 1, 0}));
            auto h = m.get_histogram()->get_weighted_counts();

            auto b = m.get_body(0).symmetry().explicit_structure();
            auto m2 = Molecule({Body{std::move(b.atoms), std::move(b.waters)}});
            set_unity_charge(m2);
            auto h2 = m2.get_histogram()->get_weighted_counts();
            CHECK(compare_hist_approx(h, h2));
        }
    }

    SECTION("two bodies with one atom each") {
        AtomFF a1({0, 0, 0}, form_factor::form_factor_t::C);
        AtomFF a2({1, 0, 0}, form_factor::form_factor_t::C);
        Molecule m({Body{std::vector{a1}}, Body{std::vector{a2}}});
        m.set_histogram_manager(choice);
        set_unity_charge(m);

        SECTION("single copy of body1") {
            m.get_body(0).symmetry().add(make_unique_point_sym({0, 1, 0}, {0, 0, 0}));
            // atoms: {0,0,0}, {1,0,0}, copy: {0,1,0}
            auto h = m.get_histogram()->get_weighted_counts();
            check_hist(h, {RES(0, 3), RES(1, 4), RES(std::numbers::sqrt2, 2)});
        }

        SECTION("copies on both bodies") {
            m.get_body(0).symmetry().add(make_unique_point_sym({0, 1, 0}, {0, 0, 0}));
            m.get_body(1).symmetry().add(make_unique_point_sym({0, 1, 0}, {0, 0, 0}));
            // atoms: {0,0,0}, {1,0,0}, copies: {0,1,0}, {1,1,0}
            auto h = m.get_histogram()->get_weighted_counts();
            check_hist(h, {
                RES(0, 4),
                RES(1, 8),
                RES(std::numbers::sqrt2, 4)
            });
        }

        SECTION("rotation with explicit_structure comparison") {
            m.get_body(0).symmetry().add(make_unique_point_sym({3, 0, 0}, {0, 0, 1}));
            auto h = m.get_histogram()->get_weighted_counts();

            auto b = m.get_body(0).symmetry().explicit_structure();
            Molecule m2({Body{std::move(b.atoms), std::move(b.waters)}, Body{std::vector{a2}}});
            set_unity_charge(m2);
            auto h2 = m2.get_histogram()->get_weighted_counts();
            CHECK(compare_hist_approx(h, h2));
        }
    }

    SECTION("multi-atom body with rotation (explicit_structure comparison)") {
        // Non-trivial: cm is between atoms so rotation moves copies away from simple translation
        AtomFF a1({ 1, 0, 0}, form_factor::form_factor_t::C);
        AtomFF a2({-1, 0, 0}, form_factor::form_factor_t::C);
        Molecule m({Body{std::vector{a1, a2}}});
        m.set_histogram_manager(choice);
        set_unity_charge(m);

        SECTION("rotation about y-axis") {
            m.get_body(0).symmetry().add(make_unique_point_sym({5, 0, 0}, {0, 1, 0}));
            auto h = m.get_histogram()->get_weighted_counts();

            auto b = m.get_body(0).symmetry().explicit_structure();
            auto m2 = Molecule({Body{std::move(b.atoms), std::move(b.waters)}});
            set_unity_charge(m2);
            auto h2 = m2.get_histogram()->get_weighted_counts();
            CHECK(compare_hist_approx(h, h2));
        }

        SECTION("rotation about z-axis") {
            m.get_body(0).symmetry().add(make_unique_point_sym({0, 3, 0}, {0, 0, 1}));
            auto h = m.get_histogram()->get_weighted_counts();

            auto b = m.get_body(0).symmetry().explicit_structure();
            auto m2 = Molecule({Body{std::move(b.atoms), std::move(b.waters)}});
            set_unity_charge(m2);
            auto h2 = m2.get_histogram()->get_weighted_counts();
            CHECK(compare_hist_approx(h, h2));
        }
    }
};

TEST_CASE("SymmetryManager: PointSymmetry", "[gpu]") {
    settings::exv::exv_method = settings::exv::ExvMethod::None; // the expected histograms use the unmodified atomic weights
    settings::molecule::implicit_hydrogens = false;
    SECTION("SymmetryManager") {
        test_point_symmetry(settings::hist::HistogramManagerChoice::HistogramSymmetryManagerMT);
    }
    SECTION("PartialSymmetryManager") {
        test_point_symmetry(settings::hist::HistogramManagerChoice::PartialHistogramSymmetryManagerMT);
    }
}

static auto test_polyhedral_symmetry = [] (settings::hist::HistogramManagerChoice choice) {
    static std::random_device rd;
    static std::mt19937 gen(rd());
    static std::uniform_real_distribution<> d(-10, 10);
    static std::uniform_real_distribution<> r(-std::numbers::pi, std::numbers::pi);

    auto make_group = GENERATE(
        +[] () -> std::unique_ptr<symmetry::IPolyhedralSymmetry> {return std::make_unique<symmetry::TetrahedralSymmetry>();},
        +[] () -> std::unique_ptr<symmetry::IPolyhedralSymmetry> {return std::make_unique<symmetry::OctahedralSymmetry>();},
        +[] () -> std::unique_ptr<symmetry::IPolyhedralSymmetry> {return std::make_unique<symmetry::IcosahedralSymmetry>();}
    );
    int n_atoms = GENERATE(1, 4);

    // build a body, apply a polyhedral symmetry, and compare the reused-distance histogram
    // against the ground truth obtained by explicitly materialising every copy
    for (int i = 0; i < 3; ++i) {
        std::vector<AtomFF> atoms;
        atoms.reserve(n_atoms);
        for (int j = 0; j < n_atoms; ++j) {
            atoms.push_back(AtomFF({d(gen), d(gen), d(gen)}, form_factor::form_factor_t::C));
        }

        Molecule m({Body{atoms}});
        m.set_histogram_manager(choice);
        set_unity_charge(m);

        auto sym = make_group();
        sym->translation = {d(gen), d(gen), d(gen)};
        sym->rotation = {r(gen), r(gen), r(gen)};
        m.get_body(0).symmetry().add(std::move(sym));

        auto h = m.get_histogram()->get_weighted_counts();

        auto b = m.get_body(0).symmetry().explicit_structure();
        auto m2 = Molecule({Body{std::move(b.atoms), std::move(b.waters)}});
        set_unity_charge(m2);
        auto h2 = m2.get_histogram()->get_weighted_counts();

        CHECK(compare_hist_approx(h, h2));
    }
};

TEST_CASE("SymmetryManager: PolyhedralSymmetry", "[gpu]") {
    settings::exv::exv_method = settings::exv::ExvMethod::None; // the expected histograms use the unmodified atomic weights
    settings::molecule::implicit_hydrogens = false;
    SECTION("SymmetryManager") {
        test_polyhedral_symmetry(settings::hist::HistogramManagerChoice::HistogramSymmetryManagerMT);
    }
    SECTION("PartialSymmetryManager") {
        test_polyhedral_symmetry(settings::hist::HistogramManagerChoice::PartialHistogramSymmetryManagerMT);
    }
}

static auto test_polyhedral_symmetry_lysozyme = [] (settings::hist::HistogramManagerChoice choice) {
    static std::random_device rd;
    static std::mt19937 gen(rd());
    static std::uniform_real_distribution<> d(-10, 10);
    static std::uniform_real_distribution<> r(-std::numbers::pi, std::numbers::pi);

    Molecule m({Body("tests/files/2epe.pdb")});
    m.set_histogram_manager(choice);
    m.generate_new_hydration();
    set_unity_charge(m);

    auto sym = std::make_unique<symmetry::TetrahedralSymmetry>();
    sym->translation = {d(gen), d(gen), d(gen)};
    sym->rotation = {r(gen), r(gen), r(gen)};
    m.get_body(0).symmetry().add(std::move(sym));
    auto h = m.get_histogram()->get_weighted_counts();

    auto b = m.get_body(0).symmetry().explicit_structure();
    auto m2 = Molecule({Body{std::move(b.atoms), m.get_waters()}});
    set_unity_charge(m2);
    auto h2 = m2.get_histogram()->get_weighted_counts();

    CHECK(compare_hist_approx(h, h2));
};

TEST_CASE("SymmetryManager: PolyhedralSymmetry on hydrated lysozyme", "[gpu]") {
    settings::exv::exv_method = settings::exv::ExvMethod::None; // the simple exv makes the atomic and water terms nearly cancel, so bin noise exceeds the relative tolerance
    settings::molecule::implicit_hydrogens = false;
    SECTION("SymmetryManager") {
        test_polyhedral_symmetry_lysozyme(settings::hist::HistogramManagerChoice::HistogramSymmetryManagerMT);
    }
    SECTION("PartialSymmetryManager") {
        test_polyhedral_symmetry_lysozyme(settings::hist::HistogramManagerChoice::PartialHistogramSymmetryManagerMT);
    }
}

static auto test_composite_symmetry = [] (settings::hist::HistogramManagerChoice choice) {
    static std::random_device rd;
    static std::mt19937 gen(rd());
    static std::uniform_real_distribution<> d(-8, 8);

    // build inner/outer sub-symmetries; the nesting "inner-outer" replicates the inner unit.
    // p2_c2_c3 is a 3-level nesting Composite(p2, Composite(c2, c3)) -- the form the parser builds for "p2-c2-c3"
    enum class kind {p2_c3, c2_c3, c3_c2, p2_c2_c3};
    auto nesting = GENERATE(kind::p2_c3, kind::c2_c3, kind::c3_c2, kind::p2_c2_c3);
    int n_atoms = GENERATE(1, 3);

    auto make_cyclic = [](double angle, int reps, Vector3<double> offset) {
        return std::make_unique<symmetry::CyclicSymmetry>(
            symmetry::CyclicSymmetry::Relation{offset},
            symmetry::CyclicSymmetry::Repeat{{0, 0, 1}, angle},
            reps
        );
    };

    for (int i = 0; i < 3; ++i) {
        std::vector<AtomFF> atoms;
        atoms.reserve(n_atoms);
        for (int j = 0; j < n_atoms; ++j) {
            atoms.push_back(AtomFF({d(gen), d(gen), d(gen)}, form_factor::form_factor_t::C));
        }

        Molecule m({Body{atoms}});
        m.set_histogram_manager(choice);
        set_unity_charge(m);

        std::unique_ptr<symmetry::ISymmetry> inner, outer;
        switch (nesting) {
            case kind::p2_c3:
                inner = std::make_unique<symmetry::PointSymmetry>(Vector3<double>{4, 1, 0}, Vector3<double>{0, 0, 0});
                outer = make_cyclic(2*std::numbers::pi/3, 2, {6, 0, 0});
                break;
            case kind::c2_c3:
                inner = make_cyclic(std::numbers::pi, 1, {3, 0, 0});
                outer = make_cyclic(2*std::numbers::pi/3, 2, {7, 0, 0});
                break;
            case kind::c3_c2:
                inner = make_cyclic(2*std::numbers::pi/3, 2, {3, 0, 0});
                outer = make_cyclic(std::numbers::pi, 1, {8, 0, 0});
                break;
            case kind::p2_c2_c3:
                // outer is itself a composite -> the final wrap below yields Composite(p2, Composite(c2, c3))
                inner = std::make_unique<symmetry::PointSymmetry>(Vector3<double>{4, 1, 0}, Vector3<double>{0, 0, 0});
                outer = std::make_unique<symmetry::CompositeSymmetry>(
                    make_cyclic(std::numbers::pi, 1, {3, 0, 0}),   // c2
                    make_cyclic(2*std::numbers::pi/3, 2, {7, 0, 0}) // c3
                );
                break;
        }
        m.get_body(0).symmetry().add(std::make_unique<symmetry::CompositeSymmetry>(std::move(inner), std::move(outer)));

        auto h = m.get_histogram()->get_weighted_counts();

        auto b = m.get_body(0).symmetry().explicit_structure();
        auto m2 = Molecule({Body{std::move(b.atoms), std::move(b.waters)}});
        set_unity_charge(m2);
        auto h2 = m2.get_histogram()->get_weighted_counts();

        CHECK(compare_hist_approx(h, h2));
    }
};

TEST_CASE("SymmetryManager: CompositeSymmetry", "[gpu]") {
    settings::exv::exv_method = settings::exv::ExvMethod::None; // the expected histograms use the unmodified atomic weights
    settings::molecule::implicit_hydrogens = false;
    SECTION("SymmetryManager") {
        test_composite_symmetry(settings::hist::HistogramManagerChoice::HistogramSymmetryManagerMT);
    }
    SECTION("PartialSymmetryManager") {
        test_composite_symmetry(settings::hist::HistogramManagerChoice::PartialHistogramSymmetryManagerMT);
    }
}

static auto test_reference_symmetry = [] (settings::hist::HistogramManagerChoice choice) {
    static std::random_device rd;
    static std::mt19937 gen(rd());
    static std::uniform_real_distribution<> d(-8, 8);

    // a cyclic symmetry shared by two bodies, replicating the {body0, body1} pair as a unit
    auto[angle, reps] = GENERATE(
        std::make_pair(std::numbers::pi, 1),         // shared c2
        std::make_pair(2*std::numbers::pi/3, 2)      // shared c3
    );
    int n_atoms = GENERATE(1, 3);

    for (int i = 0; i < 3; ++i) {
        auto random_atoms = [&](int n) {
            std::vector<AtomFF> atoms;
            atoms.reserve(n);
            for (int j = 0; j < n; ++j) {atoms.push_back(AtomFF({d(gen), d(gen), d(gen)}, form_factor::form_factor_t::C));}
            return atoms;
        };
        Molecule m({Body{random_atoms(n_atoms)}, Body{random_atoms(n_atoms+1)}});
        m.set_histogram_manager(choice);
        set_unity_charge(m);

        symmetry::CyclicSymmetry base(
            symmetry::CyclicSymmetry::Relation{{6, 0, 0}},
            symmetry::CyclicSymmetry::Repeat{{0, 0, 1}, angle},
            reps
        );
        // body 0 owns the shared symmetry; body 1 holds a view onto it (located by body+slot)
        m.get_body(0).symmetry().add(std::make_unique<symmetry::ReferenceSymmetry>(
            std::make_unique<symmetry::CyclicSymmetry>(base), std::vector<int>{0, 1}, std::vector<int>{0, 0}, &m
        ));
        m.get_body(1).symmetry().add(std::make_unique<symmetry::ReferenceSymmetryView>(&m, 0, 0));

        auto h = m.get_histogram()->get_weighted_counts();

        // ground truth: materialise every copy of both bodies explicitly
        auto b0 = m.get_body(0).symmetry().explicit_structure();
        auto b1 = m.get_body(1).symmetry().explicit_structure();
        Molecule m2({Body{std::move(b0.atoms), std::move(b0.waters)}, Body{std::move(b1.atoms), std::move(b1.waters)}});
        set_unity_charge(m2);
        auto h2 = m2.get_histogram()->get_weighted_counts();

        CHECK(compare_hist_approx(h, h2));
    }
};

TEST_CASE("SymmetryManager: ReferenceSymmetry", "[gpu]") {
    settings::exv::exv_method = settings::exv::ExvMethod::None; // the expected histograms use the unmodified atomic weights
    settings::molecule::implicit_hydrogens = false;
    SECTION("SymmetryManager") {
        test_reference_symmetry(settings::hist::HistogramManagerChoice::HistogramSymmetryManagerMT);
    }
    SECTION("PartialSymmetryManager") {
        test_reference_symmetry(settings::hist::HistogramManagerChoice::PartialHistogramSymmetryManagerMT);
    }
}

static auto test_reference_symmetry_dihedral = [] (settings::hist::HistogramManagerChoice choice) {
    static std::random_device rd;
    static std::mt19937 gen(rd());
    static std::uniform_real_distribution<> d(-8, 8);
    int n_atoms = GENERATE(1, 3);

    for (int i = 0; i < 3; ++i) {
        auto random_atoms = [&](int n) {
            std::vector<AtomFF> atoms;
            atoms.reserve(n);
            for (int j = 0; j < n; ++j) {atoms.push_back(AtomFF({d(gen), d(gen), d(gen)}, form_factor::form_factor_t::C));}
            return atoms;
        };
        Molecule m({Body{random_atoms(n_atoms)}, Body{random_atoms(n_atoms+1)}});
        m.set_histogram_manager(choice);
        set_unity_charge(m);

        auto base = std::make_unique<symmetry::DihedralSymmetry<2>>();
        base->translation = {6, 0, 0};
        // body 0 owns the shared symmetry; body 1 holds a view onto it (located by body+slot)
        m.get_body(0).symmetry().add(std::make_unique<symmetry::ReferenceSymmetry>(
            std::move(base), std::vector<int>{0, 1}, std::vector<int>{0, 0}, &m
        ));
        m.get_body(1).symmetry().add(std::make_unique<symmetry::ReferenceSymmetryView>(&m, 0, 0));

        auto h = m.get_histogram()->get_weighted_counts();

        // ground truth: materialise every copy of both bodies explicitly
        auto b0 = m.get_body(0).symmetry().explicit_structure();
        auto b1 = m.get_body(1).symmetry().explicit_structure();
        Molecule m2({Body{std::move(b0.atoms), std::move(b0.waters)}, Body{std::move(b1.atoms), std::move(b1.waters)}});
        set_unity_charge(m2);
        auto h2 = m2.get_histogram()->get_weighted_counts();

        CHECK(compare_hist_approx(h, h2));
    }
};

TEST_CASE("SymmetryManager: ReferenceSymmetry with dihedral base", "[gpu]") {
    settings::exv::exv_method = settings::exv::ExvMethod::None; // the expected histograms use the unmodified atomic weights
    settings::molecule::implicit_hydrogens = false;
    SECTION("SymmetryManager") {
        test_reference_symmetry_dihedral(settings::hist::HistogramManagerChoice::HistogramSymmetryManagerMT);
    }
    SECTION("PartialSymmetryManager") {
        test_reference_symmetry_dihedral(settings::hist::HistogramManagerChoice::PartialHistogramSymmetryManagerMT);
    }
}

static auto test_reference_symmetry_after_transform = [] (settings::hist::HistogramManagerChoice choice) {
    static std::random_device rd;
    static std::mt19937 gen(rd());
    static std::uniform_real_distribution<> d(-8, 8);
    static std::uniform_real_distribution<> d_angle(-std::numbers::pi, std::numbers::pi);

    auto[angle, reps] = GENERATE(
        std::make_pair(std::numbers::pi, 1),         // shared c2
        std::make_pair(2*std::numbers::pi/3, 2)      // shared c3
    );

    auto random_atoms = [&](int n) {
        std::vector<AtomFF> atoms;
        atoms.reserve(n);
        for (int j = 0; j < n; ++j) {atoms.push_back(AtomFF({d(gen), d(gen), d(gen)}, form_factor::form_factor_t::C));}
        return atoms;
    };
    Molecule m({Body{random_atoms(3)}, Body{random_atoms(4)}});
    m.set_histogram_manager(choice);
    set_unity_charge(m);

    symmetry::CyclicSymmetry base(
        symmetry::CyclicSymmetry::Relation{{6, 0, 0}},
        symmetry::CyclicSymmetry::Repeat{{0, 0, 1}, angle},
        reps
    );
    m.get_body(0).symmetry().add(std::make_unique<symmetry::ReferenceSymmetry>(
        std::make_unique<symmetry::CyclicSymmetry>(base), std::vector<int>{0, 1}, std::vector<int>{0, 0}, &m
    ));
    m.get_body(1).symmetry().add(std::make_unique<symmetry::ReferenceSymmetryView>(&m, 0, 0));

    auto ground_truth = [&] {
        auto b0 = m.get_body(0).symmetry().explicit_structure();
        auto b1 = m.get_body(1).symmetry().explicit_structure();
        Molecule m2({Body{std::move(b0.atoms), std::move(b0.waters)}, Body{std::move(b1.atoms), std::move(b1.waters)}});
        set_unity_charge(m2);
        return m2.get_histogram()->get_weighted_counts();
    };

    CHECK(compare_hist_approx(m.get_histogram()->get_weighted_counts(), ground_truth()));

    // rigidly rotate+translate BOTH participating bodies by the same transform, about their shared combined cm
    auto* ref = dynamic_cast<symmetry::ReferenceSymmetry*>(m.get_body(0).symmetry().get(0));
    Vector3<double> pivot = ref->combined_cm();
    Vector3<double> axis{d(gen), d(gen), d(gen)};
    axis = axis/axis.magnitude();
    auto R = matrix::rotation_matrix<double>(axis, d_angle(gen));
    Vector3<double> t{d(gen), d(gen), d(gen)};
    for (int i = 0; i < 2; ++i) {
        auto& body = m.get_body(i);
        body.translate(-pivot);
        body.rotate(R);
        body.translate(pivot + t);
    }

    CHECK(compare_hist_approx(m.get_histogram()->get_weighted_counts(), ground_truth()));
};

TEST_CASE("SymmetryManager: ReferenceSymmetry stays consistent with ground truth after a further rigid transform", "[gpu]") {
    settings::exv::exv_method = settings::exv::ExvMethod::None; // the expected histograms use the unmodified atomic weights
    settings::molecule::implicit_hydrogens = false;
    SECTION("SymmetryManager") {
        test_reference_symmetry_after_transform(settings::hist::HistogramManagerChoice::HistogramSymmetryManagerMT);
    }
    SECTION("PartialSymmetryManager") {
        test_reference_symmetry_after_transform(settings::hist::HistogramManagerChoice::PartialHistogramSymmetryManagerMT);
    }
}

TEST_CASE("ReferenceSymmetry: combined centre of mass is mass-weighted, matching a single body's own centre of mass", "[gpu]") {
    settings::molecule::implicit_hydrogens = false;

    std::vector<AtomFF> atoms_a{AtomFF({0, 0, 0}, form_factor::form_factor_t::C), AtomFF({1, 0, 0}, form_factor::form_factor_t::C), AtomFF({0, 1, 0}, form_factor::form_factor_t::C)};
    std::vector<AtomFF> atoms_b{
        AtomFF({5, 0, 0}, form_factor::form_factor_t::S), AtomFF({5, 1, 0}, form_factor::form_factor_t::S),
        AtomFF({5, 0, 1}, form_factor::form_factor_t::S), AtomFF({5, 1, 1}, form_factor::form_factor_t::S)
    };

    // "plain": one body holding all the atoms, with a plain (non-shared) symmetry
    std::vector<AtomFF> all_atoms = atoms_a;
    all_atoms.insert(all_atoms.end(), atoms_b.begin(), atoms_b.end());
    Molecule m_plain({Body{all_atoms}});
    m_plain.set_histogram_manager(settings::hist::HistogramManagerChoice::PartialHistogramSymmetryManagerMT);
    set_unity_charge(m_plain);
    m_plain.get_body(0).symmetry().add(std::make_unique<symmetry::CyclicSymmetry>(
        symmetry::CyclicSymmetry::Relation{{6, 0, 0}}, symmetry::CyclicSymmetry::Repeat{{0, 0, 1}, std::numbers::pi}, 1
    ));

    // "reference": the same atoms split across two bodies sharing a ReferenceSymmetry with identical parameters
    Molecule m_ref({Body{atoms_a}, Body{atoms_b}});
    m_ref.set_histogram_manager(settings::hist::HistogramManagerChoice::PartialHistogramSymmetryManagerMT);
    set_unity_charge(m_ref);
    m_ref.get_body(0).symmetry().add(std::make_unique<symmetry::ReferenceSymmetry>(
        std::make_unique<symmetry::CyclicSymmetry>(
            symmetry::CyclicSymmetry::Relation{{6, 0, 0}}, symmetry::CyclicSymmetry::Repeat{{0, 0, 1}, std::numbers::pi}, 1
        ),
        std::vector<int>{0, 1}, std::vector<int>{0, 0}, &m_ref
    ));
    m_ref.get_body(1).symmetry().add(std::make_unique<symmetry::ReferenceSymmetryView>(&m_ref, 0, 0));

    CHECK(compare_hist_approx(m_plain.get_histogram()->get_weighted_counts(), m_ref.get_histogram()->get_weighted_counts()));

    // translating the whole assembly rigidly must preserve the match
    Vector3<double> t{2, -3, 1};
    m_plain.get_body(0).translate(t);
    m_ref.get_body(0).translate(t);
    m_ref.get_body(1).translate(t);

    CHECK(compare_hist_approx(m_plain.get_histogram()->get_weighted_counts(), m_ref.get_histogram()->get_weighted_counts()));
}

// A symmetry is anchored to the body it belongs to, so any rigid motion of the base body must carry its copies along
// with it. The assembly - and therefore the scattering - is then invariant under real-space moves, leaving the symmetry
// parameters as the only ones that can change it.
namespace {
    std::vector<AtomFF> make_atoms(const Vector3<double>& offset = {0, 0, 0}) {
        std::vector<AtomFF> atoms = {
            AtomFF({ 1.0,  0.0,  0.0}, form_factor::form_factor_t::C),
            AtomFF({-1.0,  0.5,  0.2}, form_factor::form_factor_t::C),
            AtomFF({ 0.3, -1.4,  0.9}, form_factor::form_factor_t::C),
            AtomFF({ 2.1,  0.7, -1.1}, form_factor::form_factor_t::C)
        };
        for (auto& a : atoms) {a.coordinates() += offset;}
        return atoms;
    }

    // an arbitrary rigid motion: a rotation about an arbitrary pivot, followed by a translation. Whoever moves a body owns its orientation,
    // so the new one is reported to the symmetries exactly as TransformStrategy::restore_symmetry does during a refinement.
    void move_rigidly(Body& b, const Vector3<double>& pivot) {
        auto R = matrix::rotation_matrix<double>({0.4, -0.9, 0.3});
        b.translate(-pivot);
        b.rotate(R);
        b.translate(pivot + Vector3<double>{3, -2, 5});
        b.symmetry().set_orientation(R);
    }

    // two bodies sharing a single c3 about their combined centre: body 0 owns the symmetry, body 1 holds a view of it
    Molecule make_reference_molecule();

    Molecule make_molecule(std::vector<Body>&& bodies) {
        Molecule m(std::move(bodies));
        m.set_histogram_manager(settings::hist::HistogramManagerChoice::HistogramSymmetryManagerMT);
        set_unity_charge(m);
        return m;
    }

    Molecule make_reference_molecule() {
        auto m = make_molecule({Body{make_atoms()}, Body{make_atoms({5, 1, -2})}});
        auto base = std::make_unique<symmetry::CyclicSymmetry>(
            Vector3<double>{20, 0, 0}, Vector3<double>{0, 0, 0}, Vector3<double>{0, 0, 1}, 2*std::numbers::pi/3, 2
        );
        m.get_body(0).symmetry().add(std::make_unique<symmetry::ReferenceSymmetry>(std::move(base), std::vector{0, 1}, std::vector{0, 0}, &m));
        m.get_body(1).symmetry().add(std::make_unique<symmetry::ReferenceSymmetryView>(&m, 0, 0));
        return m;
    }
}

TEST_CASE("Symmetry: rigid motion of the base body leaves the assembly unchanged", "[gpu]") {
    settings::molecule::implicit_hydrogens = false;

    SECTION("PointSymmetry") {
        auto m = make_molecule({Body{make_atoms()}});
        m.get_body(0).symmetry().add(std::make_unique<symmetry::PointSymmetry>(Vector3<double>{8, 0, 0}, Vector3<double>{0.3, 0.7, 0.2}));

        auto h1 = m.get_histogram()->get_weighted_counts();
        move_rigidly(m.get_body(0), m.get_body(0).get_cm());
        CHECK(compare_hist_approx(h1, m.get_histogram()->get_weighted_counts()));
    }

    SECTION("PointSymmetry, rotated about a pivot away from the cm") {
        auto m = make_molecule({Body{make_atoms()}});
        m.get_body(0).symmetry().add(std::make_unique<symmetry::PointSymmetry>(Vector3<double>{8, 0, 0}, Vector3<double>{0.3, 0.7, 0.2}));

        auto h1 = m.get_histogram()->get_weighted_counts();
        move_rigidly(m.get_body(0), {-11, 4, 7});
        CHECK(compare_hist_approx(h1, m.get_histogram()->get_weighted_counts()));
    }

    SECTION("CyclicSymmetry") {
        auto m = make_molecule({Body{make_atoms()}});
        m.get_body(0).symmetry().add(std::make_unique<symmetry::CyclicSymmetry>(
            Vector3<double>{8, 0, 0}, Vector3<double>{0, 0, 0}, Vector3<double>{0, 0, 1}, 2*std::numbers::pi/3, 2
        ));

        auto h1 = m.get_histogram()->get_weighted_counts();
        move_rigidly(m.get_body(0), m.get_body(0).get_cm());
        CHECK(compare_hist_approx(h1, m.get_histogram()->get_weighted_counts()));
    }

    SECTION("polyhedral and dihedral symmetries") {
        auto name = GENERATE(std::string("tetrahedral"), "octahedral", "icosahedral", "d3", "dp4");
        auto m = make_molecule({Body{make_atoms()}});
        auto sym = symmetry::create(name);
        symmetry::for_each_leaf(*sym, [] (symmetry::ISymmetry& leaf) {
            auto t = leaf.span_translation();
            auto r = leaf.span_rotation();
            t[0] = 9;
            r[0] = 0.6;
        });
        m.get_body(0).symmetry().add(std::move(sym));

        auto h1 = m.get_histogram()->get_weighted_counts();
        move_rigidly(m.get_body(0), m.get_body(0).get_cm());
        CHECK(compare_hist_approx(h1, m.get_histogram()->get_weighted_counts()));
    }

    SECTION("CompositeSymmetry") {
        auto m = make_molecule({Body{make_atoms()}});
        m.get_body(0).symmetry().add(std::make_unique<symmetry::CompositeSymmetry>(
            std::make_unique<symmetry::PointSymmetry>(Vector3<double>{6, 0, 0}, Vector3<double>{0.3, 0.7, 0.2}),
            std::make_unique<symmetry::CyclicSymmetry>(
                Vector3<double>{15, 0, 0}, Vector3<double>{0, 0, 0}, Vector3<double>{0, 0, 1}, 2*std::numbers::pi/3, 2
            )
        ));

        auto h1 = m.get_histogram()->get_weighted_counts();
        move_rigidly(m.get_body(0), m.get_body(0).get_cm());
        CHECK(compare_hist_approx(h1, m.get_histogram()->get_weighted_counts()));
    }

    SECTION("ReferenceSymmetry: the whole group moves rigidly") {
        auto m = make_reference_molecule();

        auto h1 = m.get_histogram()->get_weighted_counts();
        Vector3<double> pivot = {-3, 2, 1};
        move_rigidly(m.get_body(0), pivot);
        move_rigidly(m.get_body(1), pivot);
        CHECK(compare_hist_approx(h1, m.get_histogram()->get_weighted_counts()));
    }
}

// A shared symmetry replicates the participating bodies as one asymmetric unit, so every copy must be placed by a single operator acting on all of them.
// If each body reoriented its own copies, the participants of a copy would drift apart as soon as their orientations diverged - which they do, since the
// optimiser moves each body independently - and the assembly would stop being symmetric.
TEST_CASE("ReferenceSymmetry: copies stay congruent when participants are moved independently", "[gpu]") {
    settings::molecule::implicit_hydrogens = false;

    auto m = make_reference_molecule();

    // only body 0 is reoriented, so the two participants no longer share an orientation
    auto R = matrix::rotation_matrix<double>({0.4, -0.9, 0.3});
    auto pivot = m.get_body(0).get_cm();
    m.get_body(0).translate(-pivot);
    m.get_body(0).rotate(R);
    m.get_body(0).translate(pivot);
    m.get_body(0).symmetry().set_orientation(R);

    auto A = m.get_body(0).symmetry().explicit_structure(); // [body | copy 1 | copy 2], in that order
    auto B = m.get_body(1).symmetry().explicit_structure();
    std::size_t nA = m.get_body(0).size_atom(), nB = m.get_body(1).size_atom();

    // copy k of body 0 and copy k of body 1 must be related to the two bodies by the same isometry, so every cross distance is preserved copy-for-copy
    for (std::size_t k = 1; k <= 2; ++k) {
        for (std::size_t i = 0; i < nA; ++i) {
            for (std::size_t j = 0; j < nB; ++j) {
                double d0 = A.atoms[i].coordinates().distance(B.atoms[j].coordinates());
                double dk = A.atoms[k*nA+i].coordinates().distance(B.atoms[k*nB+j].coordinates());
                INFO("copy " << k << ", atoms " << i << " and " << j);
                CHECK_THAT(dk, Catch::Matchers::WithinAbs(d0, 1e-9));
            }
        }
    }
}

// Fuzz test: stack random symmetries of every type onto small random structures and verify the reuse-based SymmetryManagers 
// reproduce the brute-force explicit_structure histogram. The generators respect the calculator's hard limit on the 
// per-partial-histogram scale factor: at most x30 on any job, except exactly x60 for a standalone icosahedral group. The 
// dominant scale is the self-correlation, 1 + size_symmetry_total() per body, so each body's total copy count is bounded below:
//   - cyclic/point/composite stacks keep the per-body copy sum well under 29 (self-scale <= 30)
//   - polyhedral groups are applied standalone: T/O/I give self-scales 12/24/60 (60 is the special case)
namespace {
    std::mt19937& rng() {static std::mt19937 g(std::random_device{}()); return g;}
    double rnd(double lo, double hi) {return std::uniform_real_distribution<>(lo, hi)(rng());}
    int rndi(int lo, int hi) {return std::uniform_int_distribution<>(lo, hi)(rng());}
    Vector3<double> rnd_vec(double m) {return {rnd(-m, m), rnd(-m, m), rnd(-m, m)};}
    Vector3<double> rnd_axis() {
        Vector3<double> v = rnd_vec(1);
        if (v.magnitude() < 1e-3) {return {0, 0, 1};}
        v.normalize();
        return v;
    }

    // a cyclic c_n with n in [2, max_n]; contributes (n-1) copies, internal scale <= n
    std::unique_ptr<symmetry::ISymmetry> rnd_cyclic(int max_n) {
        int n = rndi(2, max_n);
        return std::make_unique<symmetry::CyclicSymmetry>(
            symmetry::CyclicSymmetry::Relation{rnd_vec(8)},
            symmetry::CyclicSymmetry::Repeat{rnd_axis(), 2*std::numbers::pi/n},
            n-1
        );
    }

    std::unique_ptr<symmetry::ISymmetry> rnd_point() {
        return std::make_unique<symmetry::PointSymmetry>(rnd_vec(8), rnd_vec(std::numbers::pi));
    }

    // a 2-level composite of small cyclics; product of orders <= 9, so self-scale and internal scales <= 9
    std::unique_ptr<symmetry::ISymmetry> rnd_composite() {
        return std::make_unique<symmetry::CompositeSymmetry>(rnd_cyclic(3), rnd_cyclic(3));
    }

    // a randomly-oriented polyhedral group; icosahedral only when it may stand alone (self-scale 60)
    std::unique_ptr<symmetry::ISymmetry> rnd_polyhedral(bool allow_icosahedral) {
        std::unique_ptr<symmetry::IPolyhedralSymmetry> p;
        switch (rndi(0, allow_icosahedral ? 2 : 1)) {
            case 0:  p = std::make_unique<symmetry::TetrahedralSymmetry>(); break;
            case 1:  p = std::make_unique<symmetry::OctahedralSymmetry>();  break;
            default: p = std::make_unique<symmetry::IcosahedralSymmetry>(); break;
        }
        p->translation = rnd_vec(8);
        p->rotation = rnd_vec(std::numbers::pi);
        return p;
    }

    // give one body a random symmetry configuration that stays within the scale limits
    void add_random_symmetries(Body& body) {
        switch (rndi(0, 4)) {
            case 0: body.symmetry().add(rnd_cyclic(6)); break;                 // single cyclic, self-scale <= 6
            case 1: body.symmetry().add(rnd_point()); break;                   // single point, self-scale 2
            case 2: body.symmetry().add(rnd_polyhedral(true)); break;          // standalone T/O/I, self-scale 12/24/60
            case 3: body.symmetry().add(rnd_composite()); break;               // single composite, self-scale <= 9
            case 4: {                                                          // a stack of light cyclic/point symmetries
                int budget = 10;                                               // keep self-scale = 1 + sum(copies) <= 11
                for (int k = 0; k < 3; ++k) {
                    auto s = (rndi(0, 1) != 0) ? rnd_cyclic(3) : rnd_point();
                    int copies = s->repetitions();
                    if (copies > budget) {break;}
                    budget -= copies;
                    body.symmetry().add(std::move(s));
                }
                if (body.size_symmetry() == 0) {body.symmetry().add(rnd_point());}
                break;
            }
            default: break;
        }
    }

    void run_fuzz(settings::hist::HistogramManagerChoice choice) {
        for (int iter = 0; iter < 30; ++iter) {
            int n_bodies = rndi(1, 2);
            std::vector<Body> bodies;
            for (int b = 0; b < n_bodies; ++b) {
                std::vector<AtomFF> atoms;
                for (int j = 0, na = rndi(1, 3); j < na; ++j) {atoms.emplace_back(rnd_vec(8), form_factor::form_factor_t::C);}
                bodies.emplace_back(std::move(atoms));
            }
            Molecule m(std::move(bodies));
            m.set_histogram_manager(choice);
            for (int b = 0; b < n_bodies; ++b) {add_random_symmetries(m.get_body(b));}
            set_unity_charge(m);

            auto h = m.get_histogram()->get_weighted_counts();

            // ground truth: materialise every copy explicitly and histogram with the plain manager
            std::vector<Body> explicit_bodies;
            for (int b = 0; b < n_bodies; ++b) {
                auto e = m.get_body(b).symmetry().explicit_structure();
                explicit_bodies.emplace_back(std::move(e.atoms), std::move(e.waters));
            }
            Molecule m2(std::move(explicit_bodies));
            set_unity_charge(m2);
            auto h2 = m2.get_histogram()->get_weighted_counts();

            INFO("fuzz iteration " << iter);
            CHECK(compare_hist_approx(h, h2));
        }
    }
}

TEST_CASE("SymmetryManager: random mixed-symmetry fuzz") {
    settings::exv::exv_method = settings::exv::ExvMethod::None; // the expected histograms use the unmodified atomic weights
    settings::molecule::implicit_hydrogens = false;
    SECTION("SymmetryManager") {
        run_fuzz(settings::hist::HistogramManagerChoice::HistogramSymmetryManagerMT);
    }
    SECTION("PartialSymmetryManager") {
        run_fuzz(settings::hist::HistogramManagerChoice::PartialHistogramSymmetryManagerMT);
    }
}
