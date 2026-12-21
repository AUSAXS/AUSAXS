#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <data/Body.h>
#include <data/Molecule.h>
#include <data/symmetry/CyclicSymmetry.h>
#include <data/symmetry/PredefinedSymmetries.h>
#include <rigidbody/Rigidbody.h>
#include <rigidbody/constraints/DistanceConstraintCM.h>
#include <rigidbody/detail/SystemSpecification.h>
#include <settings/All.h>

using namespace ausaxs;
using namespace ausaxs::data;
using namespace ausaxs::rigidbody;

struct fixture {
    // the centre of mass of each body lies between its two atoms
    AtomFF c1  = AtomFF({0, 0, 0}, form_factor::form_factor_t::C);
    AtomFF nh1 = AtomFF({8, 0, 0}, form_factor::form_factor_t::NH);
    AtomFF c2  = AtomFF({0, 0, 4}, form_factor::form_factor_t::C);
    AtomFF nh2 = AtomFF({8, 0, 4}, form_factor::form_factor_t::NH);

    Body b1 = Body(std::vector<AtomFF>{c1, nh1});
    Body b2 = Body(std::vector<AtomFF>{c2, nh2});
    std::vector<Body> ap = {b1, b2};
};

TEST_CASE_METHOD(fixture, "DistanceConstraintCM::constructor") {
    settings::molecule::implicit_hydrogens = false;
    Rigidbody rb{Molecule(ap)};
    auto& protein = rb.molecule;

    SECTION("anchors at the centres of mass") {
        constraints::DistanceConstraintCM c(&rb, {.body = 0}, {.body = 1});
        CHECK(c.get_anchor1().body.body == 0);
        CHECK(c.get_anchor2().body.body == 1);
        CHECK_THAT(c.get_anchor1().position(rb).distance(protein.get_body(0).get_cm()), Catch::Matchers::WithinAbs(0, 1e-9));
        CHECK_THAT(c.get_anchor2().position(rb).distance(protein.get_body(1).get_cm()), Catch::Matchers::WithinAbs(0, 1e-9));
    }

    SECTION("d_target is set to current distance at construction") {
        constraints::DistanceConstraintCM c(&rb, {.body = 0}, {.body = 1});
        CHECK_THAT(c.get_target_distance(), Catch::Matchers::WithinAbs(4.0, 1e-9)); // the bodies are identical and 4A apart along z
    }

    SECTION("stores symmetry indices") {
        protein.get_body(0).symmetry().add(symmetry::type::c2);
        constraints::DistanceConstraintCM c(&rb, {.body = 0, .symmetry = 0, .replica = 1}, {.body = 1});
        CHECK(c.get_anchor1().body.symmetry == 0);
        CHECK(c.get_anchor1().body.replica == 1);
        CHECK(c.get_anchor2().body.symmetry == -1);
    }
}

TEST_CASE_METHOD(fixture, "DistanceConstraintCM::evaluate") {
    settings::molecule::implicit_hydrogens = false;
    Rigidbody rb{Molecule(ap)};

    SECTION("relaxed") {
        constraints::DistanceConstraintCM c(&rb, {.body = 0}, {.body = 1});
        CHECK(c.evaluate() == 0);
    }

    SECTION("stretched") {
        constraints::DistanceConstraintCM c(&rb, {.body = 0}, {.body = 1});

        rb.conformation->absolute_parameters.parameters[0].translation += Vector3<double>(0, 0, -2);
        CHECK(c.evaluate() != 0);

        rb.conformation->absolute_parameters.parameters[0].translation += Vector3<double>(0, 0, 2);
        CHECK(c.evaluate() == 0);
    }

    SECTION("compressed") {
        constraints::DistanceConstraintCM c(&rb, {.body = 0}, {.body = 1});

        rb.conformation->absolute_parameters.parameters[0].translation += Vector3<double>(0, 0, 2);
        CHECK(c.evaluate() != 0);

        rb.conformation->absolute_parameters.parameters[0].translation += Vector3<double>(0, 0, -2);
        CHECK(c.evaluate() == 0);
    }

    SECTION("rotating a body about its own centre does not affect constraint") {
        constraints::DistanceConstraintCM c(&rb, {.body = 0}, {.body = 1});
        rb.conformation->absolute_parameters.parameters[0].rotation = {0.4, -0.9, 0.3};
        CHECK(c.evaluate() == 0);
    }

    SECTION("unrelated body translation does not affect constraint") {
        Body b3 = Body(std::vector<AtomFF>{AtomFF({10, 0, 0}, form_factor::form_factor_t::C)});
        std::vector<Body> ap3 = {b1, b2, b3};
        Rigidbody rb2{Molecule(ap3)};
        constraints::DistanceConstraintCM c(&rb2, {.body = 0}, {.body = 1});

        rb2.conformation->absolute_parameters.parameters[2].translation += Vector3<double>(5, 0, 0);
        CHECK(c.evaluate() == 0);
    }

    SECTION("symmetries on unrelated body do not affect real-real constraint") {
        Body b3 = Body(std::vector<AtomFF>{AtomFF({10, 0, 0}, form_factor::form_factor_t::C)});
        std::vector<Body> ap3 = {b1, b2, b3};
        Rigidbody rb2{Molecule(ap3)};
        auto& protein2 = rb2.molecule;
        constraints::DistanceConstraintCM c(&rb2, {.body = 0}, {.body = 1});

        protein2.get_body(2).symmetry().add(symmetry::type::c2);
        auto* sym2 = static_cast<symmetry::CyclicSymmetry*>(protein2.get_body(2).symmetry().get(0));
        sym2->_initial_relation.translation = {3, 0, 0};
        CHECK(c.evaluate() == 0);

        rb2.conformation->absolute_parameters.parameters[2].translation += Vector3<double>(5, 0, 0);
        CHECK(c.evaluate() == 0);
    }
}

TEST_CASE_METHOD(fixture, "DistanceConstraintCM::evaluate with symmetry") {
    settings::molecule::implicit_hydrogens = false;
    Rigidbody rb{Molecule(ap)};
    auto& protein = rb.molecule;

    protein.get_body(0).symmetry().add(symmetry::type::c2);
    auto* sym = static_cast<symmetry::CyclicSymmetry*>(protein.get_body(0).symmetry().get(0));
    sym->_initial_relation.translation = {5, 0, 0};

    SECTION("relaxed") {
        constraints::DistanceConstraintCM c(&rb, {.body = 0, .symmetry = 0, .replica = 1}, {.body = 1});
        CHECK(c.evaluate() == 0);
    }

    SECTION("stretched") {
        constraints::DistanceConstraintCM c(&rb, {.body = 0, .symmetry = 0, .replica = 1}, {.body = 1});

        rb.conformation->absolute_parameters.parameters[0].translation += Vector3<double>(1, 0, 0);
        CHECK(c.evaluate() != 0);

        rb.conformation->absolute_parameters.parameters[0].translation += Vector3<double>(-1, 0, 0);
        CHECK(c.evaluate() == 0);
    }

    SECTION("changing tracked symmetry translation changes result") {
        constraints::DistanceConstraintCM c(&rb, {.body = 0, .symmetry = 0, .replica = 1}, {.body = 1});
        sym->_initial_relation.translation = {8, 0, 0}; // was 5
        CHECK(c.evaluate() != 0);
        sym->_initial_relation.translation = {5, 0, 0};
        CHECK(c.evaluate() == 0);
    }

    SECTION("changing untracked symmetry on constrained body does not affect result") {
        protein.get_body(0).symmetry().add(symmetry::type::c2); // sym index 1, not tracked
        auto* sym1 = static_cast<symmetry::CyclicSymmetry*>(protein.get_body(0).symmetry().get(1));
        sym1->_initial_relation.translation = {0.5, 0, 0};
        constraints::DistanceConstraintCM c(&rb, {.body = 0, .symmetry = 0, .replica = 1}, {.body = 1});
        sym1->_initial_relation.translation = {9, 0, 0}; // modify sym1 - constraint tracks sym0
        CHECK(c.evaluate() == 0);
    }

    SECTION("symmetry and translation on unrelated body does not affect result") {
        Body b3 = Body(std::vector<AtomFF>{AtomFF({10, 0, 0}, form_factor::form_factor_t::C)});
        Rigidbody rb2{Molecule(std::vector<Body>{b1, b2, b3})};
        auto& protein2 = rb2.molecule;
        protein2.get_body(0).symmetry().add(symmetry::type::c2);
        auto* sym2 = static_cast<symmetry::CyclicSymmetry*>(protein2.get_body(0).symmetry().get(0));
        sym2->_initial_relation.translation = {5, 0, 0};
        constraints::DistanceConstraintCM c(&rb2, {.body = 0, .symmetry = 0, .replica = 1}, {.body = 1});

        protein2.get_body(2).symmetry().add(symmetry::type::c2);
        auto* sym3 = static_cast<symmetry::CyclicSymmetry*>(protein2.get_body(2).symmetry().get(0));
        sym3->_initial_relation.translation = {3, 0, 0};
        rb2.conformation->absolute_parameters.parameters[2].translation += Vector3<double>(5, 0, 0);
        CHECK(c.evaluate() == 0);
    }
}

TEST_CASE_METHOD(fixture, "DistanceConstraintCM::evaluate symmetry-symmetry") {
    settings::molecule::implicit_hydrogens = false;
    Rigidbody rb{Molecule(ap)};
    auto& protein = rb.molecule;

    // Both body0 and body1 get a c2 symmetry with a small initial translation.
    // isym1={0,1} and isym2={0,1}: both endpoints are symmetric replicas.
    protein.get_body(0).symmetry().add(symmetry::type::c2);
    protein.get_body(1).symmetry().add(symmetry::type::c2);
    auto* sym_b0 = static_cast<symmetry::CyclicSymmetry*>(protein.get_body(0).symmetry().get(0));
    auto* sym_b1 = static_cast<symmetry::CyclicSymmetry*>(protein.get_body(1).symmetry().get(0));
    sym_b0->_initial_relation.translation = {0.5, 0, 0};
    sym_b1->_initial_relation.translation = {0.5, 0, 0};

    SECTION("relaxed") {
        constraints::DistanceConstraintCM c(&rb, {.body = 0, .symmetry = 0, .replica = 1}, {.body = 1, .symmetry = 0, .replica = 1});
        CHECK(c.evaluate() == 0);
    }

    SECTION("translating body0 changes result") {
        constraints::DistanceConstraintCM c(&rb, {.body = 0, .symmetry = 0, .replica = 1}, {.body = 1, .symmetry = 0, .replica = 1});
        rb.conformation->absolute_parameters.parameters[0].translation += Vector3<double>(1, 0, 0);
        CHECK(c.evaluate() != 0);
        rb.conformation->absolute_parameters.parameters[0].translation += Vector3<double>(-1, 0, 0);
        CHECK(c.evaluate() == 0);
    }

    SECTION("translating body1 changes result") {
        constraints::DistanceConstraintCM c(&rb, {.body = 0, .symmetry = 0, .replica = 1}, {.body = 1, .symmetry = 0, .replica = 1});
        rb.conformation->absolute_parameters.parameters[1].translation += Vector3<double>(1, 0, 0);
        CHECK(c.evaluate() != 0);
        rb.conformation->absolute_parameters.parameters[1].translation += Vector3<double>(-1, 0, 0);
        CHECK(c.evaluate() == 0);
    }

    SECTION("translating unrelated body does not affect result") {
        Body b3 = Body(std::vector<AtomFF>{AtomFF({10, 0, 0}, form_factor::form_factor_t::C)});
        Rigidbody rb2{Molecule(std::vector<Body>{b1, b2, b3})};
        auto& protein2 = rb2.molecule;
        protein2.get_body(0).symmetry().add(symmetry::type::c2);
        protein2.get_body(1).symmetry().add(symmetry::type::c2);
        auto* sym2_b0 = static_cast<symmetry::CyclicSymmetry*>(protein2.get_body(0).symmetry().get(0));
        auto* sym2_b1 = static_cast<symmetry::CyclicSymmetry*>(protein2.get_body(1).symmetry().get(0));
        sym2_b0->_initial_relation.translation = {0.5, 0, 0};
        sym2_b1->_initial_relation.translation = {0.5, 0, 0};
        constraints::DistanceConstraintCM c(&rb2, {.body = 0, .symmetry = 0, .replica = 1}, {.body = 1, .symmetry = 0, .replica = 1});

        rb2.conformation->absolute_parameters.parameters[2].translation += Vector3<double>(5, 0, 0);
        CHECK(c.evaluate() == 0);
    }

    SECTION("changing tracked symmetry on body0 changes result") {
        constraints::DistanceConstraintCM c(&rb, {.body = 0, .symmetry = 0, .replica = 1}, {.body = 1, .symmetry = 0, .replica = 1});
        sym_b0->_initial_relation.translation = {1.5, 0, 0};
        CHECK(c.evaluate() != 0);
        sym_b0->_initial_relation.translation = {0.5, 0, 0};
        CHECK(c.evaluate() == 0);
    }

    SECTION("changing tracked symmetry on body1 changes result") {
        constraints::DistanceConstraintCM c(&rb, {.body = 0, .symmetry = 0, .replica = 1}, {.body = 1, .symmetry = 0, .replica = 1});
        sym_b1->_initial_relation.translation = {1.5, 0, 0};
        CHECK(c.evaluate() != 0);
        sym_b1->_initial_relation.translation = {0.5, 0, 0};
        CHECK(c.evaluate() == 0);
    }

    SECTION("changing untracked symmetry on body0 does not affect result") {
        protein.get_body(0).symmetry().add(symmetry::type::c2); // sym index 1, not tracked
        auto* sym1_b0 = static_cast<symmetry::CyclicSymmetry*>(protein.get_body(0).symmetry().get(1));
        sym1_b0->_initial_relation.translation = {0.5, 0, 0};
        constraints::DistanceConstraintCM c(&rb, {.body = 0, .symmetry = 0, .replica = 1}, {.body = 1, .symmetry = 0, .replica = 1});
        sym1_b0->_initial_relation.translation = {3, 0, 0}; // modify sym1 - constraint tracks sym0
        CHECK(c.evaluate() == 0);
    }
}
