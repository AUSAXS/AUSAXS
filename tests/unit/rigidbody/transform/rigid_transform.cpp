#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <data/Body.h>
#include <data/Molecule.h>
#include <math/MatrixUtils.h>
#include <rigidbody/BodySplitter.h>
#include <rigidbody/Rigidbody.h>
#include <rigidbody/constraints/ConstraintManager.h>
#include <rigidbody/constraints/DistanceConstraintBond.h>
#include <rigidbody/constraints/DistanceConstraint.h>
#include <rigidbody/detail/SystemSpecification.h>
#include <rigidbody/parameters/BodyTransformParametersAbsolute.h>
#include <rigidbody/parameters/ParameterGenerationStrategy.h>  // IWYU pragma: keep
#include <rigidbody/transform/RigidTransform.h>
#include <settings/All.h>

#include <support/rb_metadata.h>

#include <numbers>

using namespace ausaxs;
using namespace ausaxs::data;
using namespace ausaxs::rigidbody;

TEST_CASE("RigidTransform::apply single body group") {
    settings::molecule::implicit_hydrogens = false;
    settings::grid::min_bins = 10;

    SECTION("single body behaves like SingleTransform") {
        AtomFF a1({0, 0, 0}, form_factor::form_factor_t::C);
        AtomFF a2({1, 0, 0}, form_factor::form_factor_t::C);
        
        Body b1(std::vector<AtomFF>{a1});
        Body b2(std::vector<AtomFF>{a2});
        
        Rigidbody rigidbody(Molecule{std::vector<Body>{b1, b2}});
        test::mark_backbone_carbons(rigidbody.molecule);
        rigidbody.constraints->add_constraint(
            std::make_unique<constraints::DistanceConstraintBond>(&rigidbody, 0, 1)
        );
        
        rigidbody::transform::RigidTransform transformer(&rigidbody);
        auto* constraint = rigidbody.constraints->discoverable_constraints[0].get();
        
        auto cm0_before = rigidbody.molecule.get_body(0).get_cm();
        auto cm1_before = rigidbody.molecule.get_body(1).get_cm();
        
        // Apply transformation
        transformer.apply({{0, 2, 0}, {0, 0, 0}}, constraint, constraint->get_anchor1().body.body);
        
        // At least one body should have changed position
        auto cm0_after = rigidbody.molecule.get_body(0).get_cm();
        auto cm1_after = rigidbody.molecule.get_body(1).get_cm();
        
        bool body0_moved = (cm0_after - cm0_before).norm() > 1e-10;
        bool body1_moved = (cm1_after - cm1_before).norm() > 1e-10;
        REQUIRE((body0_moved || body1_moved));
    }
}

TEST_CASE("RigidTransform::apply multi-body group") {
    settings::molecule::implicit_hydrogens = false;
    settings::grid::min_bins = 10;

    SECTION("linear chain - transform smaller side") {
        // Create chain: 0 - 1 - 2 - 3
        AtomFF a1({0, 0, 0}, form_factor::form_factor_t::C);
        AtomFF a2({1, 0, 0}, form_factor::form_factor_t::C);
        AtomFF a3({2, 0, 0}, form_factor::form_factor_t::C);
        AtomFF a4({3, 0, 0}, form_factor::form_factor_t::C);
        
        Body b1(std::vector<AtomFF>{a1});
        Body b2(std::vector<AtomFF>{a2});
        Body b3(std::vector<AtomFF>{a3});
        Body b4(std::vector<AtomFF>{a4});
        
        Rigidbody rigidbody(Molecule{std::vector<Body>{b1, b2, b3, b4}});
        test::mark_backbone_carbons(rigidbody.molecule);
        rigidbody.constraints->add_constraint(
            std::make_unique<constraints::DistanceConstraintBond>(&rigidbody, 0, 1)
        );
        rigidbody.constraints->add_constraint(
            std::make_unique<constraints::DistanceConstraintBond>(&rigidbody, 1, 2)
        );
        rigidbody.constraints->add_constraint(
            std::make_unique<constraints::DistanceConstraintBond>(&rigidbody, 2, 3)
        );
        
        rigidbody::transform::RigidTransform transformer(&rigidbody);
        
        // Transform at constraint 1 (between bodies 1 and 2)
        // Should move the smaller group
        auto* constraint = rigidbody.constraints->discoverable_constraints[1].get();
        
        auto cm0_before = rigidbody.molecule.get_body(0).get_cm();
        auto cm1_before = rigidbody.molecule.get_body(1).get_cm();
        auto cm2_before = rigidbody.molecule.get_body(2).get_cm();
        auto cm3_before = rigidbody.molecule.get_body(3).get_cm();
        
        transformer.apply({{0, 1, 0}, {0, 0, 0}}, constraint, constraint->get_anchor1().body.body);
        
        // At least some bodies should have moved
        auto cm0_after = rigidbody.molecule.get_body(0).get_cm();
        auto cm1_after = rigidbody.molecule.get_body(1).get_cm();
        auto cm2_after = rigidbody.molecule.get_body(2).get_cm();
        auto cm3_after = rigidbody.molecule.get_body(3).get_cm();
        
        bool any_moved = (cm0_after - cm0_before).norm() > 1e-10 ||
                        (cm1_after - cm1_before).norm() > 1e-10 ||
                        (cm2_after - cm2_before).norm() > 1e-10 ||
                        (cm3_after - cm3_before).norm() > 1e-10;
        REQUIRE(any_moved);
    }

    SECTION("rigid rotation of group") {
        // Create simple two-body system
        AtomFF a1({-1, 0, 0}, form_factor::form_factor_t::C);
        AtomFF a2({0, 0, 0}, form_factor::form_factor_t::C);
        AtomFF a3({1, 0, 0}, form_factor::form_factor_t::C);
        
        Body b1(std::vector<AtomFF>{a1});
        Body b2(std::vector<AtomFF>{a2});
        Body b3(std::vector<AtomFF>{a3});
        
        Rigidbody rigidbody(Molecule{std::vector<Body>{b1, b2, b3}});
        test::mark_backbone_carbons(rigidbody.molecule);
        rigidbody.constraints->add_constraint(
            std::make_unique<constraints::DistanceConstraintBond>(&rigidbody, 0, 1)
        );
        rigidbody.constraints->add_constraint(
            std::make_unique<constraints::DistanceConstraintBond>(&rigidbody, 1, 2)
        );
        
        rigidbody::transform::RigidTransform transformer(&rigidbody);
        
        // Transform at constraint 1 - should rotate bodies 0 and 1 together
        auto* constraint = rigidbody.constraints->discoverable_constraints[1].get();
        
        // Store initial distance between bodies 0 and 1
        auto initial_dist = (rigidbody.molecule.get_body(0).get_cm() - 
                            rigidbody.molecule.get_body(1).get_cm()).norm();
        
        // Apply 90-degree rotation
        transformer.apply({{0, 0, 0}, {0, 0, std::numbers::pi/2}}, constraint, constraint->get_anchor1().body.body);
        
        // Distance between bodies 0 and 1 should be preserved (rigid)
        auto final_dist = (rigidbody.molecule.get_body(0).get_cm() - 
                          rigidbody.molecule.get_body(1).get_cm()).norm();
        
        REQUIRE_THAT(final_dist, Catch::Matchers::WithinAbs(initial_dist, 1e-10));
    }
}

TEST_CASE("RigidTransform::apply branched structure") {
    settings::molecule::implicit_hydrogens = false;
    settings::grid::scaling = 2;

    SECTION("T-shaped structure") {
        // Create T-shape:
        //     2
        //     |
        // 0 - 1 - 3
        
        AtomFF a1({-1, 0, 0}, form_factor::form_factor_t::C);
        AtomFF a2({0, 0, 0}, form_factor::form_factor_t::C);
        AtomFF a3({0, 1, 0}, form_factor::form_factor_t::C);
        AtomFF a4({1, 0, 0}, form_factor::form_factor_t::C);
        
        Body b1(std::vector<AtomFF>{a1});
        Body b2(std::vector<AtomFF>{a2});
        Body b3(std::vector<AtomFF>{a3});
        Body b4(std::vector<AtomFF>{a4});
        
        Rigidbody rigidbody(Molecule{std::vector<Body>{b1, b2, b3, b4}});
        test::mark_backbone_carbons(rigidbody.molecule);
        rigidbody.constraints->add_constraint(
            std::make_unique<constraints::DistanceConstraintBond>(&rigidbody, 0, 1)
        );
        rigidbody.constraints->add_constraint(
            std::make_unique<constraints::DistanceConstraintBond>(&rigidbody, 1, 2)
        );
        rigidbody.constraints->add_constraint(
            std::make_unique<constraints::DistanceConstraintBond>(&rigidbody, 1, 3)
        );
        
        rigidbody::transform::RigidTransform transformer(&rigidbody);
        
        // Transform at constraint 0 - should move only body 0
        auto* constraint0 = rigidbody.constraints->discoverable_constraints[0].get();
        transformer.apply({{0, 2, 0}, {0, 0, 0}}, constraint0, constraint0->get_anchor1().body.body);
        
        // Body 0 moved
        REQUIRE_THAT(rigidbody.molecule.get_body(0).get_cm().y(), Catch::Matchers::WithinAbs(2.0, 1e-10));
        
        // Others should not have moved
        REQUIRE_THAT(rigidbody.molecule.get_body(1).get_cm().x(), Catch::Matchers::WithinAbs(0.0, 1e-10));
        REQUIRE_THAT(rigidbody.molecule.get_body(2).get_cm().y(), Catch::Matchers::WithinAbs(1.0, 1e-10));
        REQUIRE_THAT(rigidbody.molecule.get_body(3).get_cm().x(), Catch::Matchers::WithinAbs(1.0, 1e-10));
    }
}

TEST_CASE("RigidTransform::undo") {
    settings::molecule::implicit_hydrogens = false;
    settings::grid::min_bins = 25;

    SECTION("undo restores all bodies in group") {
        AtomFF a1({0, 0, 0}, form_factor::form_factor_t::C);
        AtomFF a2({1, 0, 0}, form_factor::form_factor_t::C);
        AtomFF a3({2, 0, 0}, form_factor::form_factor_t::C);
        
        Body b1(std::vector<AtomFF>{a1});
        Body b2(std::vector<AtomFF>{a2});
        Body b3(std::vector<AtomFF>{a3});
        
        Rigidbody rigidbody(Molecule{std::vector<Body>{b1, b2, b3}});
        test::mark_backbone_carbons(rigidbody.molecule);
        rigidbody.constraints->add_constraint(
            std::make_unique<constraints::DistanceConstraintBond>(&rigidbody, 0, 1)
        );
        rigidbody.constraints->add_constraint(
            std::make_unique<constraints::DistanceConstraintBond>(&rigidbody, 1, 2)
        );
        
        rigidbody::transform::RigidTransform transformer(&rigidbody);
        auto* constraint = rigidbody.constraints->discoverable_constraints[1].get();
        
        auto cm0_before = rigidbody.molecule.get_body(0).get_cm();
        auto cm1_before = rigidbody.molecule.get_body(1).get_cm();
        auto params0_before = rigidbody.conformation->absolute_parameters.parameters[0];
        auto params1_before = rigidbody.conformation->absolute_parameters.parameters[1];
        
        // Apply transformation
        transformer.apply({{5, 5, 5}, {0.5, 0.5, 0.5}}, constraint, constraint->get_anchor1().body.body);
        
        // Undo
        transformer.undo();
        
        // Check restoration
        auto cm0_after = rigidbody.molecule.get_body(0).get_cm();
        auto cm1_after = rigidbody.molecule.get_body(1).get_cm();
        auto params0_after = rigidbody.conformation->absolute_parameters.parameters[0];
        auto params1_after = rigidbody.conformation->absolute_parameters.parameters[1];
        
        REQUIRE_THAT(cm0_after.x(), Catch::Matchers::WithinAbs(cm0_before.x(), 1e-10));
        REQUIRE_THAT(cm1_after.x(), Catch::Matchers::WithinAbs(cm1_before.x(), 1e-10));
        REQUIRE_THAT(params0_after.translation.x(), Catch::Matchers::WithinAbs(params0_before.translation.x(), 1e-10));
        REQUIRE_THAT(params1_after.translation.x(), Catch::Matchers::WithinAbs(params1_before.translation.x(), 1e-10));
    }
}

TEST_CASE("RigidTransform: Secondary body parameter updates") {
    settings::general::verbose = false;
    settings::grid::min_bins = 250;
    settings::molecule::implicit_hydrogens = false;

    auto bodies = BodySplitter::split("tests/files/LAR1-2.pdb", {9, 99, 199});
    Rigidbody rigidbody(std::move(bodies));
    rigidbody.constraints->generate_constraints(settings::rigidbody::ConstraintGenerationStrategyChoice::Backbone);
    // Note: Do not call generate_new_hydration() here - it changes CM after Conformation is created

    auto& transformer = rigidbody.transformer;
    auto& param_gen = rigidbody.parameter_generator;
    
    // Transform via a constraint - RigidTransform will choose which side to transform
    int ibody = 1;
    auto* constraint = rigidbody.constraints->get_body_constraints(ibody).at(0);

    // Store initial parameters for all bodies
    std::vector<rigidbody::parameter::BodyTransformParametersAbsolute> initial_params = rigidbody.conformation->absolute_parameters.parameters;
    
    // Also store initial body CMs
    std::vector<Vector3<double>> initial_cms;
    initial_cms.reserve(rigidbody.molecule.size_body());
    for (int i = 0; i < rigidbody.molecule.size_body(); ++i) {
        initial_cms.push_back(rigidbody.molecule.get_body(i).get_cm());
    }

    // Apply transformation
    auto new_params = param_gen->next(ibody);
    transformer->apply(new_params, constraint, ibody);

    // At least one body should have updated parameters (the rigid group that was transformed)
    int bodies_updated = 0;
    for (int i = 0; i < rigidbody.molecule.size_body(); ++i) {
        auto& updated = rigidbody.conformation->absolute_parameters.parameters[i];
        auto& original = initial_params[i];

        if (updated.rotation != original.rotation || updated.translation != original.translation) {
            bodies_updated++;
        }
    }

    INFO("RigidTransform should update at least one body's parameters");
    REQUIRE(bodies_updated >= 1);

    // Verify parameters can reconstruct the current state for ALL bodies
    for (int i = 0; i < rigidbody.molecule.size_body(); ++i) {
        auto& current_body = rigidbody.molecule.get_body(i);
        auto& params = rigidbody.conformation->absolute_parameters.parameters[i];
        auto& original = rigidbody.conformation->initial_conformation[i];

        // Reconstruct from original + parameters
        Body reconstructed = original;
        reconstructed.rotate(matrix::rotation_matrix(params.rotation));
        reconstructed.translate(params.translation);

        auto current_cm = current_body.get_cm();
        auto reconstructed_cm = reconstructed.get_cm();

        INFO("Body " << i << " reconstruction should match current position");
        REQUIRE_THAT(reconstructed_cm.x(), Catch::Matchers::WithinAbs(current_cm.x(), 1e-3));
        REQUIRE_THAT(reconstructed_cm.y(), Catch::Matchers::WithinAbs(current_cm.y(), 1e-3));
        REQUIRE_THAT(reconstructed_cm.z(), Catch::Matchers::WithinAbs(current_cm.z(), 1e-3));
    }
}

TEST_CASE("RigidTransform: Internal constraints within group preserved") {
    settings::general::verbose = false;
    settings::grid::min_bins = 250;
    settings::molecule::implicit_hydrogens = false;

    auto bodies = BodySplitter::split("tests/files/LAR1-2.pdb", {9, 99, 199});
    Rigidbody rigidbody(std::move(bodies));
    rigidbody.constraints->generate_constraints(settings::rigidbody::ConstraintGenerationStrategyChoice::Backbone);
    rigidbody.molecule.generate_new_hydration();

    auto& transformer = rigidbody.transformer;
    auto& param_gen = rigidbody.parameter_generator;

    // For a chain A-B-C with constraints A-B and B-C:
    // When transforming at constraint A-B:
    //   - If body A is moved, constraint A-B distance can change (it's the hinge)
    //   - Constraint B-C should be preserved (B and C stay together)
    // When transforming at constraint B-C:
    //   - Constraint A-B should be preserved
    //   - Constraint B-C distance can change

    // Record initial constraint distances
    std::vector<double> initial_distances;
    for (const auto& constraint : rigidbody.constraints->discoverable_constraints) {
        auto dist = (constraint->get_anchor1().position(rigidbody) - constraint->get_anchor2().position(rigidbody)).norm();
        initial_distances.push_back(dist);
    }

    // Transform using constraint 0 (between body 0 and 1)
    // This should preserve constraint 1 (between body 1 and 2)
    auto* constraint0 = rigidbody.constraints->discoverable_constraints[0].get();
    auto params = param_gen->next(0);
    transformer->apply(params, constraint0, 0u);

    // Check constraint 1 (not the hinge) is preserved
    auto* c1 = rigidbody.constraints->discoverable_constraints[1].get();
    double new_distance_1 = (c1->get_anchor1().position(rigidbody) - c1->get_anchor2().position(rigidbody)).norm();
    INFO("Constraint 1 (internal to non-moving group) should be preserved");
    REQUIRE_THAT(new_distance_1, Catch::Matchers::WithinAbs(initial_distances[1], 0.1));
}

TEST_CASE("RigidTransform: Orbital motion correctness") {
    settings::general::verbose = false;
    settings::molecule::implicit_hydrogens = false;
    settings::grid::scaling = 2;

    // Create simple test bodies with known geometry - bodies at x = -3, 0, +3
    // Atoms must be within 4 angstroms for valid distance constraints
    AtomFF a1({-3, 0, 0}, form_factor::form_factor_t::C);
    AtomFF a2({0, 0, 0}, form_factor::form_factor_t::C);
    AtomFF a3({3, 0, 0}, form_factor::form_factor_t::C);
    
    Body b1 = Body(std::vector<AtomFF>{a1});
    Body b2 = Body(std::vector<AtomFF>{a2});
    Body b3 = Body(std::vector<AtomFF>{a3});

    Rigidbody rigidbody(Molecule{std::vector<Body>{b1, b2, b3}});
    test::mark_backbone_carbons(rigidbody.molecule);

    // Manually create constraints: 0 - 1 - 2 (only 0-1 constraint so transforming it affects only body 0)
    rigidbody.constraints->add_constraint(
        std::make_unique<rigidbody::constraints::DistanceConstraintBond>(&rigidbody, 0, 1)
    );

    auto& transformer = rigidbody.transformer;

    // Record initial distances
    auto initial_cm_0 = rigidbody.molecule.get_body(0).get_cm();
    auto initial_cm_1 = rigidbody.molecule.get_body(1).get_cm();
    double initial_dist = (initial_cm_0 - initial_cm_1).norm();

    // Rotate body 0 by 90 degrees around Z axis (body 1 is at origin)
    auto* constraint = rigidbody.constraints->discoverable_constraints[0].get();
    transformer->apply({{0, 0, 0}, {0, 0, std::numbers::pi/2}}, constraint, constraint->get_anchor1().body.body);

    // Verify distance is preserved (rigid relationship maintained)
    auto final_cm_0 = rigidbody.molecule.get_body(0).get_cm();
    auto final_cm_1 = rigidbody.molecule.get_body(1).get_cm();
    double final_dist = (final_cm_0 - final_cm_1).norm();

    INFO("Rigid relationship should be preserved during rotation");
    REQUIRE_THAT(final_dist, Catch::Matchers::WithinAbs(initial_dist, 1e-6));

    // Verify transformed body had its parameters updated and can be reconstructed
    auto& params_0 = rigidbody.conformation->absolute_parameters.parameters[0];
    auto& original_0 = rigidbody.conformation->initial_conformation[0];
    
    Body reconstructed = original_0;
    reconstructed.rotate(matrix::rotation_matrix(params_0.rotation));
    reconstructed.translate(params_0.translation);
    
    auto current_cm = rigidbody.molecule.get_body(0).get_cm();
    auto reconstructed_cm = reconstructed.get_cm();
    
    INFO("Transformed body orbital motion should be captured in parameters");
    REQUIRE_THAT(reconstructed_cm.x(), Catch::Matchers::WithinAbs(current_cm.x(), 1e-3));
    REQUIRE_THAT(reconstructed_cm.y(), Catch::Matchers::WithinAbs(current_cm.y(), 1e-3));
    REQUIRE_THAT(reconstructed_cm.z(), Catch::Matchers::WithinAbs(current_cm.z(), 1e-3));
}

TEST_CASE("RigidTransform: Multi-step transformation consistency") {
    settings::general::verbose = false;
    settings::grid::min_bins = 250;
    settings::molecule::implicit_hydrogens = false;

    auto bodies = BodySplitter::split("tests/files/LAR1-2.pdb", {9, 99});
    Rigidbody rigidbody(std::move(bodies));
    rigidbody.constraints->generate_constraints(settings::rigidbody::ConstraintGenerationStrategyChoice::Backbone);
    // Note: Do not call generate_new_hydration() here - it changes CM after Conformation is created

    auto& transformer = rigidbody.transformer;
    auto& param_gen = rigidbody.parameter_generator;

    // Apply multiple transformations and verify consistency is maintained throughout
    for (int iter = 0; iter < 10; ++iter) {
        int ibody = iter % rigidbody.molecule.size_body();
        if (rigidbody.constraints->get_body_constraints(ibody).empty()) continue;

        auto* constraint = rigidbody.constraints->get_body_constraints(ibody).at(0);
        auto params = param_gen->next(ibody);
        transformer->apply(params, constraint, ibody);

        // Verify all bodies can be reconstructed from parameters
        for (int i = 0; i < rigidbody.molecule.size_body(); ++i) {
            auto& current_body = rigidbody.molecule.get_body(i);
            auto& body_params = rigidbody.conformation->absolute_parameters.parameters[i];
            auto& original = rigidbody.conformation->initial_conformation[i];

            Body reconstructed = original;
            reconstructed.rotate(matrix::rotation_matrix(body_params.rotation));
            reconstructed.translate(body_params.translation);

            auto current_cm = current_body.get_cm();
            auto reconstructed_cm = reconstructed.get_cm();

            INFO("After iteration " << iter << ", body " << i);
            REQUIRE_THAT(reconstructed_cm.x(), Catch::Matchers::WithinAbs(current_cm.x(), 1e-3));
            REQUIRE_THAT(reconstructed_cm.y(), Catch::Matchers::WithinAbs(current_cm.y(), 1e-3));
            REQUIRE_THAT(reconstructed_cm.z(), Catch::Matchers::WithinAbs(current_cm.z(), 1e-3));
        }
    }
}
