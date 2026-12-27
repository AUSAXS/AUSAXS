#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <data/Body.h>
#include <data/Molecule.h>
#include <rigidbody/Rigidbody.h>
#include <rigidbody/constraints/AttractorConstraint.h>
#include <rigidbody/detail/SystemSpecification.h>
#include <settings/All.h>

#include <support/rb_metadata.h>

using namespace ausaxs;
using namespace ausaxs::data;
using namespace ausaxs::rigidbody::constraints;

struct fixture {
    fixture() {
        settings::molecule::implicit_hydrogens = false;
    }

    AtomFF a1 = AtomFF({-1, -1, -1}, form_factor::form_factor_t::C);
    AtomFF a2 = AtomFF({-1,  1, -1}, form_factor::form_factor_t::C);
    AtomFF a3 = AtomFF({-1, -1,  1}, form_factor::form_factor_t::C);
    AtomFF a4 = AtomFF({-1,  1,  1}, form_factor::form_factor_t::C);
    AtomFF a5 = AtomFF({ 1, -1, -1}, form_factor::form_factor_t::C);
    AtomFF a6 = AtomFF({ 1,  1, -1}, form_factor::form_factor_t::C);
    AtomFF a7 = AtomFF({ 1, -1,  1}, form_factor::form_factor_t::C);
    AtomFF a8 = AtomFF({ 1,  1,  1}, form_factor::form_factor_t::NH);

    Body b1 = Body(std::vector{a1, a2});
    Body b2 = Body(std::vector{a3, a4});
    Body b3 = Body(std::vector{a5, a6});
    Body b4 = Body(std::vector{a7, a8});
    std::vector<Body> ap = {b1, b2, b3, b4};
};

TEST_CASE_METHOD(fixture, "AttractorConstraint::evaluate") {
    rigidbody::Rigidbody rb{Molecule(ap)};
    auto& mol = rb.molecule;
    test::mark_backbone_carbons(mol);

    double current = mol.get_body(0).get_cm().distance(mol.get_body(1).get_cm());

    AttractorConstraint a(&rb, current - 0.5, {.body = 0}, {.body = 1});
    // since target < current, attractor should penalize (distance > target)
    CHECK(a.evaluate() > 0);

    SECTION("until contact") {
        // each body is enclosed by a sphere of radius 1, plus a margin of 3
        AttractorConstraint contact(&rb, {.body = 0}, {.body = 1});
        CHECK_THAT(contact.get_target_distance(), Catch::Matchers::WithinRel(8., 1e-6));

        auto& translation = rb.conformation->absolute_parameters.parameters[1].translation;
        translation = rb.conformation->absolute_parameters.parameters[0].translation + Vector3<double>(0, 0, 7.9);
        CHECK(contact.evaluate() == 0);
        translation.z() += 2;
        CHECK(contact.evaluate() > 0);
    }
}
