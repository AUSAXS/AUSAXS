#include <catch2/catch_test_macros.hpp>

#include <data/Body.h>
#include <data/Molecule.h>
#include <rigidbody/Rigidbody.h>
#include <rigidbody/constraints/ConstraintManager.h>
#include <rigidbody/constraints/DistanceConstraintBond.h>
#include <rigidbody/selection/SequentialConstraintSelect.h>
#include <settings/All.h>

#include <support/rb_metadata.h>

using namespace ausaxs;
using namespace ausaxs::data;
using namespace ausaxs::rigidbody;
using namespace ausaxs::rigidbody::selection;

struct SelectionStrategiesFixture {
    SelectionStrategiesFixture() {
        settings::general::verbose = false;
        settings::molecule::implicit_hydrogens = false;
        
        // Create test bodies
        AtomFF a1({0, 0, 0}, form_factor::form_factor_t::C);
        AtomFF a2({3, 0, 0}, form_factor::form_factor_t::C);
        AtomFF a3({6, 0, 0}, form_factor::form_factor_t::C);
        AtomFF a4({9, 0, 0}, form_factor::form_factor_t::C);
        
        Body b1(std::vector{a1});
        Body b2(std::vector{a2});
        Body b3(std::vector{a3});
        Body b4(std::vector{a4});
        
        rb = std::make_unique<Rigidbody>(Molecule{std::vector<Body>{b1, b2, b3, b4}});
        test::mark_backbone_carbons(rb->molecule);
        
        // Add some constraints for constraint-based selection
        rb->constraints->add_constraint(std::make_unique<constraints::DistanceConstraintBond>(&rb->molecule, 0, 1));
        rb->constraints->add_constraint(std::make_unique<constraints::DistanceConstraintBond>(&rb->molecule, 1, 2));
        rb->constraints->add_constraint(std::make_unique<constraints::DistanceConstraintBond>(&rb->molecule, 2, 3));
    }
    
    std::unique_ptr<Rigidbody> rb;
};

TEST_CASE_METHOD(SelectionStrategiesFixture, "SequentialConstraintSelect: skips bodies without constraints") {
    rb->constraints->discoverable_constraints.resize(1); // only the bond between the first two bodies is left
    rb->constraints->invalidate();
    SequentialConstraintSelect selector(rb.get());

    for (int i = 0; i < 8; ++i) {
        auto [ibody, iconstraint, isymmetry] = selector.next(ParameterMask::all());
        CHECK(ibody == i % 2);
        CHECK(iconstraint == 0);
    }
}
