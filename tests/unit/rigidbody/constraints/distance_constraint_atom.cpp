#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <data/Body.h>
#include <data/Molecule.h>
#include <data/symmetry/CyclicSymmetry.h>
#include <data/symmetry/PointSymmetry.h>
#include <data/symmetry/PredefinedSymmetries.h>
#include <math/MatrixUtils.h>
#include <rigidbody/Rigidbody.h>
#include <rigidbody/constraints/DistanceConstraintAtom.h>
#include <rigidbody/detail/SystemSpecification.h>
#include <settings/All.h>

using namespace ausaxs;
using namespace ausaxs::data;
using namespace ausaxs::rigidbody;

struct fixture {
    AtomFF a1 = AtomFF({-1, -1, -1}, form_factor::form_factor_t::C);
    AtomFF a2 = AtomFF({-1,  1, -1}, form_factor::form_factor_t::C);
    AtomFF a3 = AtomFF({-1, -1,  1}, form_factor::form_factor_t::C);
    AtomFF a4 = AtomFF({-1,  1,  1}, form_factor::form_factor_t::C);
    AtomFF a5 = AtomFF({ 1, -1, -1}, form_factor::form_factor_t::C);
    AtomFF a6 = AtomFF({ 1,  1, -1}, form_factor::form_factor_t::C);
    AtomFF a7 = AtomFF({ 1, -1,  1}, form_factor::form_factor_t::C);
    AtomFF a8 = AtomFF({ 1,  1,  1}, form_factor::form_factor_t::NH);

    Body b1 = Body(std::vector<AtomFF>{a1, a2});
    Body b2 = Body(std::vector<AtomFF>{a3, a4});
    Body b3 = Body(std::vector<AtomFF>{a5, a6});
    Body b4 = Body(std::vector<AtomFF>{a7, a8});
    std::vector<Body> ap = {b1, b2, b3, b4};
};

TEST_CASE_METHOD(fixture, "DistanceConstraintAtom::constructor") {
    settings::molecule::implicit_hydrogens = false;
    Rigidbody rb{Molecule(ap)};
    auto& protein = rb.molecule;

    SECTION("basic constructor") {
        constraints::DistanceConstraintAtom c(&rb, {.body = 0}, 0, {.body = 1}, 1);
        CHECK(c.get_anchor1().body.body == 0);
        CHECK(c.get_anchor2().body.body == 1);
        CHECK_THAT(c.get_anchor1().position(rb).distance(a1.coordinates()), Catch::Matchers::WithinAbs(0, 1e-9));
        CHECK_THAT(c.get_anchor2().position(rb).distance(a4.coordinates()), Catch::Matchers::WithinAbs(0, 1e-9));
        CHECK(c.get_anchor1().body.symmetry == -1);
        CHECK(c.get_anchor2().body.symmetry == -1);
        CHECK_THAT(c.get_target_distance(), Catch::Matchers::WithinAbs(a1.coordinates().distance(a4.coordinates()), 1e-9));
    }

    SECTION("constructor stores symmetry indices") {
        protein.get_body(0).symmetry().add(symmetry::type::c2);
        constraints::DistanceConstraintAtom c(&rb, {.body = 0, .symmetry = 0, .replica = 1}, 0, {.body = 1}, 0);
        CHECK(c.get_anchor1().body.symmetry == 0);
        CHECK(c.get_anchor1().body.replica == 1);
        CHECK(c.get_anchor2().body.symmetry == -1);
    }

    SECTION("throws with an invalid atom index") {
        CHECK_THROWS(constraints::DistanceConstraintAtom(&rb, {0}, 0, {1}, 2));
        CHECK_THROWS(constraints::DistanceConstraintAtom(&rb, {0}, -1, {1}, 0));
    }

    SECTION("throws within same body") {
        CHECK_THROWS(constraints::DistanceConstraintAtom(&rb, {0}, 0, {0}, 1));
    }
}

TEST_CASE_METHOD(fixture, "DistanceConstraintAtom::evaluate") {
    settings::molecule::implicit_hydrogens = false;
    Rigidbody rb{Molecule(ap)};
    auto& protein = rb.molecule;

    SECTION("relaxed") {
        constraints::DistanceConstraintAtom c13(&rb, {.body = 0}, 0, {.body = 1}, 0);
        constraints::DistanceConstraintAtom c24(&rb, {.body = 0}, 1, {.body = 1}, 1);
        CHECK(c13.evaluate() == 0);
        CHECK(c24.evaluate() == 0);
    }

    SECTION("stretched") {
        constraints::DistanceConstraintAtom c13(&rb, {.body = 0}, 0, {.body = 1}, 0);
        constraints::DistanceConstraintAtom c24(&rb, {.body = 0}, 1, {.body = 1}, 1);

        rb.conformation->absolute_parameters.parameters[0].translation += Vector3<double>(1, 0, 0);
        CHECK(c13.evaluate() != 0);
        CHECK(c24.evaluate() != 0);

        rb.conformation->absolute_parameters.parameters[0].translation += Vector3<double>(-1, 0, 0);
        CHECK(c13.evaluate() == 0);
        CHECK(c24.evaluate() == 0);
    }

    SECTION("only affected body changes penalty") {
        constraints::DistanceConstraintAtom c13(&rb, {.body = 0}, 0, {.body = 1}, 0);
        constraints::DistanceConstraintAtom c35(&rb, {.body = 1}, 0, {.body = 2}, 0);

        rb.conformation->absolute_parameters.parameters[0].translation += Vector3<double>(1, 0, 0);
        CHECK(c13.evaluate() != 0);
        CHECK(c35.evaluate() == 0);

        // Restore body0 and translate body1: both constraints are affected
        rb.conformation->absolute_parameters.parameters[0].translation += Vector3<double>(-1, 0, 0);
        rb.conformation->absolute_parameters.parameters[1].translation += Vector3<double>(1, 0, 0);
        CHECK(c13.evaluate() != 0);
        CHECK(c35.evaluate() != 0);
    }

    SECTION("symmetries on unrelated body do not affect real-real constraint") {
        constraints::DistanceConstraintAtom c(&rb, {.body = 0}, 0, {.body = 1}, 0);
        protein.get_body(2).symmetry().add(symmetry::type::c2);
        auto* sym2 = static_cast<symmetry::CyclicSymmetry*>(protein.get_body(2).symmetry().get(0));
        sym2->_initial_relation.translation = {3, 0, 0};
        CHECK(c.evaluate() == 0);

        rb.conformation->absolute_parameters.parameters[2].translation += Vector3<double>(5, 0, 0);
        CHECK(c.evaluate() == 0);
    }
}

TEST_CASE_METHOD(fixture, "DistanceConstraintAtom::evaluate with symmetry") {
    settings::molecule::implicit_hydrogens = false;
    Rigidbody rb{Molecule(ap)};
    auto& protein = rb.molecule;

    // c2 predefined: rotation by pi around z, zero initial translation.
    // Set a non-zero initial translation directly so the symmetric replica
    // is at a distinct position from the original atom.
    protein.get_body(0).symmetry().add(symmetry::type::c2);
    auto* sym = static_cast<symmetry::CyclicSymmetry*>(protein.get_body(0).symmetry().get(0));
    sym->_initial_relation.translation = {5, 0, 0};

    SECTION("relaxed") {
        // isym1 = {0, 1}: symmetry #0 of body0, replica 1
        constraints::DistanceConstraintAtom c(&rb, {.body = 0, .symmetry = 0, .replica = 1}, 0, {.body = 1}, 0);
        CHECK(c.evaluate() == 0);
    }

    SECTION("stretched") {
        constraints::DistanceConstraintAtom c(&rb, {.body = 0, .symmetry = 0, .replica = 1}, 0, {.body = 1}, 0);

        rb.conformation->absolute_parameters.parameters[0].translation += Vector3<double>(1, 0, 0);
        CHECK(c.evaluate() != 0);

        rb.conformation->absolute_parameters.parameters[0].translation += Vector3<double>(-1, 0, 0);
        CHECK(c.evaluate() == 0);
    }

    SECTION("unrelated body translation does not affect constraint") {
        constraints::DistanceConstraintAtom c(&rb, {.body = 0, .symmetry = 0, .replica = 1}, 0, {.body = 1}, 0);

        rb.conformation->absolute_parameters.parameters[2].translation += Vector3<double>(1, 0, 0);
        CHECK(c.evaluate() == 0);
    }

    SECTION("changing tracked symmetry translation changes result") {
        constraints::DistanceConstraintAtom c(&rb, {.body = 0, .symmetry = 0, .replica = 1}, 0, {.body = 1}, 0);
        sym->_initial_relation.translation = {7, 0, 0}; // was 5
        CHECK(c.evaluate() != 0);
        sym->_initial_relation.translation = {5, 0, 0};
        CHECK(c.evaluate() == 0);
    }

    SECTION("changing untracked symmetry on constrained body does not affect result") {
        protein.get_body(0).symmetry().add(symmetry::type::c2); // sym index 1, not tracked by isym1={0,1}
        auto* sym1 = static_cast<symmetry::CyclicSymmetry*>(protein.get_body(0).symmetry().get(1));
        sym1->_initial_relation.translation = {3, 0, 0};
        constraints::DistanceConstraintAtom c(&rb, {.body = 0, .symmetry = 0, .replica = 1}, 0, {.body = 1}, 0);
        sym1->_initial_relation.translation = {9, 0, 0}; // modify sym1 - constraint tracks sym0
        CHECK(c.evaluate() == 0);
    }
}

TEST_CASE_METHOD(fixture, "DistanceConstraintAtom::evaluate symmetry-symmetry") {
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
        constraints::DistanceConstraintAtom c(&rb, {.body = 0, .symmetry = 0, .replica = 1}, 0, {.body = 1, .symmetry = 0, .replica = 1}, 0);
        CHECK(c.evaluate() == 0);
    }

    SECTION("translating body0 changes result") {
        constraints::DistanceConstraintAtom c(&rb, {.body = 0, .symmetry = 0, .replica = 1}, 0, {.body = 1, .symmetry = 0, .replica = 1}, 0);
        rb.conformation->absolute_parameters.parameters[0].translation += Vector3<double>(1, 0, 0);
        CHECK(c.evaluate() != 0);
        rb.conformation->absolute_parameters.parameters[0].translation += Vector3<double>(-1, 0, 0);
        CHECK(c.evaluate() == 0);
    }

    SECTION("translating body1 changes result") {
        constraints::DistanceConstraintAtom c(&rb, {.body = 0, .symmetry = 0, .replica = 1}, 0, {.body = 1, .symmetry = 0, .replica = 1}, 0);
        rb.conformation->absolute_parameters.parameters[1].translation += Vector3<double>(1, 0, 0);
        CHECK(c.evaluate() != 0);
        rb.conformation->absolute_parameters.parameters[1].translation += Vector3<double>(-1, 0, 0);
        CHECK(c.evaluate() == 0);
    }

    SECTION("translating unrelated body does not affect result") {
        constraints::DistanceConstraintAtom c(&rb, {.body = 0, .symmetry = 0, .replica = 1}, 0, {.body = 1, .symmetry = 0, .replica = 1}, 0);
        rb.conformation->absolute_parameters.parameters[2].translation += Vector3<double>(5, 0, 0);
        CHECK(c.evaluate() == 0);
    }

    SECTION("changing tracked symmetry on body0 changes result") {
        constraints::DistanceConstraintAtom c(&rb, {.body = 0, .symmetry = 0, .replica = 1}, 0, {.body = 1, .symmetry = 0, .replica = 1}, 0);
        sym_b0->_initial_relation.translation = {1.5, 0, 0};
        CHECK(c.evaluate() != 0);
        sym_b0->_initial_relation.translation = {0.5, 0, 0};
        CHECK(c.evaluate() == 0);
    }

    SECTION("changing tracked symmetry on body1 changes result") {
        constraints::DistanceConstraintAtom c(&rb, {.body = 0, .symmetry = 0, .replica = 1}, 0, {.body = 1, .symmetry = 0, .replica = 1}, 0);
        sym_b1->_initial_relation.translation = {1.5, 0, 0};
        CHECK(c.evaluate() != 0);
        sym_b1->_initial_relation.translation = {0.5, 0, 0};
        CHECK(c.evaluate() == 0);
    }

    SECTION("changing untracked symmetry on body0 does not affect result") {
        protein.get_body(0).symmetry().add(symmetry::type::c2); // sym index 1, not tracked
        auto* sym1_b0 = static_cast<symmetry::CyclicSymmetry*>(protein.get_body(0).symmetry().get(1));
        sym1_b0->_initial_relation.translation = {0.5, 0, 0};
        constraints::DistanceConstraintAtom c(&rb, {.body = 0, .symmetry = 0, .replica = 1}, 0, {.body = 1, .symmetry = 0, .replica = 1}, 0);
        sym1_b0->_initial_relation.translation = {3, 0, 0}; // modify sym1 - constraint tracks sym0
        CHECK(c.evaluate() == 0);
    }
}

// A constraint may target one of a body's symmetry copies rather than the body itself. The copies are generated about the body's centre of mass, so the
// anchor must be placed about that centre too, and keep matching the materialised copy once the body has been moved away from its initial pose.
TEST_CASE("DistanceConstraint: a symmetry replica is placed on the body's centre of mass") {
    settings::molecule::implicit_hydrogens = false;

    // deliberately off-centre and asymmetric, so anchoring on the wrong point cannot coincidentally give the right answer
    std::vector<AtomFF> body_atoms = {
        AtomFF({ 1.0,  0.0,  0.0}, form_factor::form_factor_t::C),
        AtomFF({-1.0,  0.5,  0.2}, form_factor::form_factor_t::C),
        AtomFF({ 0.3, -1.4,  0.9}, form_factor::form_factor_t::C),
        AtomFF({ 2.1,  0.7, -1.1}, form_factor::form_factor_t::C)
    };
    Body body{body_atoms};
    body.symmetry().add(std::make_unique<symmetry::PointSymmetry>(
        Vector3<double>{8, 0, 0}, Vector3<double>{0.3, 0.7, 0.2} // a rotated copy: a wrong anchor drops the rotation entirely
    ));
    Rigidbody rb{Molecule({body, Body{std::vector<AtomFF>{AtomFF({20, 0, 0}, form_factor::form_factor_t::C)}}})};
    auto& mol = rb.molecule;

    // ground truth: the materialised assembly, laid out as [body | copy 1]
    auto explicit_distance = [&mol] () {
        auto structure = mol.get_body(0).symmetry().explicit_structure();
        return structure.atoms[mol.get_body(0).size_atom()].coordinates().distance(mol.get_body(1).get_atom(0).coordinates());
    };

    constraints::DistanceConstraintAtom c(&rb, {.body = 0, .symmetry = 0, .replica = 1}, 0, {.body = 1}, 0); // body 0, atom 0, against copy 1 of its symmetry 0
    REQUIRE_THAT(c.get_target_distance(), Catch::Matchers::WithinAbs(explicit_distance(), 1e-9));

    SECTION("and follows the body through a rigid motion") {
        // move the body the way a transform does: update its absolute parameters, then rebuild it from its initial conformation
        Vector3<double> euler{0.4, -0.9, 0.3};
        auto& params = rb.conformation->absolute_parameters.parameters[0];
        params.rotation = euler;
        params.translation += Vector3<double>{3, -2, 5};
        auto R = matrix::rotation_matrix(euler);
        mol.get_body(0) = rb.conformation->initial_conformation[0];
        mol.get_body(0).rotate(R);
        mol.get_body(0).translate(params.translation);
        mol.get_body(0).symmetry().set_orientation(R);

        CHECK_THAT(c.distance(), Catch::Matchers::WithinAbs(explicit_distance(), 1e-9));
    }
}
