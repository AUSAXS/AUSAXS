#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>

#include <data/Molecule.h>
#include <data/symmetry/CompositeSymmetry.h>
#include <data/symmetry/ISymmetry.h>
#include <io/ExistingFile.h>
#include <math/Vector3.h>
#include <rigidbody/Rigidbody.h>
#include <rigidbody/detail/SystemSpecification.h>
#include <rigidbody/parameters/ParameterGenerationStrategy.h>  // IWYU pragma: keep
#include <rigidbody/selection/ManualSelect.h>
#include <rigidbody/sequencer/Sequencer.h>
#include <rigidbody/sequencer/detail/SequenceParser.h>
#include <rigidbody/sequencer/detail/parse_error.h>
#include <rigidbody/transform/TransformStrategy.h>  // IWYU pragma: keep
#include <settings/All.h>

#include <support/temp_file.h>

#include <vector>

using namespace ausaxs;
using namespace ausaxs::data;
using namespace ausaxs::rigidbody;
using namespace ausaxs::rigidbody::sequencer;

// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

struct SequenceParserSelectFixture {
    SequenceParserSelectFixture() {
        settings::general::verbose = false;
        settings::molecule::implicit_hydrogens = false;
        // let the grid size itself to the conformation: the symmetry-isolation case below drives several ungated symmetry perturbations, whose random
        // walk can otherwise carry a symmetry copy outside a grid pinned to this many bins
        settings::grid::min_bins = 25;
    }

    static std::unique_ptr<Sequencer> parse(const std::string& content) {
        test::TempFile config(".conf", content);
        SequenceParser parser;
        return parser.parse_file(config);
    }
};

namespace {
    // A symmetry's optimizable parameters, flattened. These are exactly what a ParameterMask governs;
    // a symmetry's other fields (e.g. a cyclic group's rotation angle) are fixed properties of the
    // symmetry type rather than free parameters, and no span exposes them.
    std::vector<double> parameters_of(symmetry::ISymmetry& sym) {
        std::vector<double> flat;
        symmetry::for_each_leaf(sym, [&flat](symmetry::ISymmetry& leaf) {
            for (double t : leaf.span_translation()) {flat.push_back(t);}
            for (double r : leaf.span_rotation()) {flat.push_back(r);}
        });
        return flat;
    }

    // Run the script's elements as execute() does, minus its hydration and fits.
    void run_elements(Sequencer& seq) {
        for (auto& e : seq._get_elements()) {e->run();}
    }
}

TEST_CASE_METHOD(SequenceParserSelectFixture, "SequenceParser::BodySelectElement inline") {
    SECTION("selecting a body name switches to ManualSelect targeting that body") {
        auto seq = parse(
            "load {\n"
            "    pdb tests/files/2epe.pdb tests/files/2epe.pdb\n"
            "    saxs tests/files/2epe.dat\n"
            "}\n"
            "select b2\n"
        );
        REQUIRE(seq != nullptr);
        run_elements(*seq);
        auto* rb = seq->_get_rigidbody();
        REQUIRE(rb != nullptr);
        REQUIRE(rb->body_selector != nullptr);
        CHECK(dynamic_cast<selection::ManualSelect*>(rb->body_selector.get()) != nullptr);
    }

    SECTION("selecting a known strategy name inline works without braces") {
        auto seq = parse(
            "load {\n"
            "    pdb tests/files/2epe.pdb tests/files/2epe.pdb\n"
            "    saxs tests/files/2epe.dat\n"
            "}\n"
            "select sequential_body\n"
        );
        REQUIRE(seq != nullptr);
        run_elements(*seq);
        auto* rb = seq->_get_rigidbody();
        REQUIRE(rb != nullptr);
        REQUIRE(rb->body_selector != nullptr);
        CHECK(dynamic_cast<selection::ManualSelect*>(rb->body_selector.get()) == nullptr);
    }

    SECTION("selecting an unknown body name or strategy is rejected") {
        CHECK_THROWS(parse(
            "load {\n"
            "    pdb tests/files/2epe.pdb\n"
            "    saxs tests/files/2epe.dat\n"
            "}\n"
            "select doesnotexist\n"
        ));
    }

    SECTION("more than one inline argument is rejected") {
        CHECK_THROWS(parse(
            "load {\n"
            "    pdb tests/files/2epe.pdb tests/files/2epe.pdb\n"
            "    saxs tests/files/2epe.dat\n"
            "}\n"
            "select b1 b2\n"
        ));
    }

    SECTION("selecting a symmetry tag targets that symmetry alone") {
        auto seq = parse(
            "load {\n"
            "    pdb tests/files/2epe.pdb\n"
            "    saxs tests/files/2epe.dat\n"
            "}\n"
            "symmetry c2\n"
            "symmetry c3\n"
            "select b1s2\n"
        );
        REQUIRE(seq != nullptr);
        run_elements(*seq);
        auto* rb = seq->_get_rigidbody();
        REQUIRE(rb != nullptr);
        REQUIRE(rb->body_selector != nullptr);
        REQUIRE(dynamic_cast<selection::ManualSelect*>(rb->body_selector.get()) != nullptr);

        auto selection = rb->body_selector->next_mask();
        CHECK(selection.ibody == 0);
        // a symmetry-targeted selection must never drag its constraint group along, since the group's
        // symmetry parameters are applied to its primary body rather than the selected one
        CHECK(selection.iconstraint == -1);
        CHECK_FALSE(selection.mask.real_translation);
        CHECK_FALSE(selection.mask.real_rotation);
        REQUIRE(selection.mask.target_symmetry.has_value());
        CHECK(selection.mask.target_symmetry.value() == 1); // b1s2 -> the second declared symmetry
    }

    SECTION("a replica tag resolves to the same symmetry as its short form") {
        auto seq = parse(
            "load {\n"
            "    pdb tests/files/2epe.pdb\n"
            "    saxs tests/files/2epe.dat\n"
            "}\n"
            "symmetry c2\n"
            "symmetry c3\n"
            "select b1s2r2\n"
        );
        REQUIRE(seq != nullptr);
        run_elements(*seq);
        auto* rb = seq->_get_rigidbody();
        REQUIRE(rb != nullptr);
        REQUIRE(rb->body_selector != nullptr);

        // all replicas of a symmetry are generated from its one shared parameter set, so b1s2r2 targets
        // exactly what b1s2 does
        auto selection = rb->body_selector->next_mask();
        CHECK(selection.ibody == 0);
        REQUIRE(selection.mask.target_symmetry.has_value());
        CHECK(selection.mask.target_symmetry.value() == 1);
    }

    SECTION("a symmetry shared between bodies resolves to the body owning it") {
        // splitting a symmetric body leaves the first fragment owning the shared symmetry and the rest holding non-owning views onto it. Only the owner's
        // copy carries parameters, so a tag naming any other participant has to resolve there - it is the only name that body has for the symmetry.
        auto tag = GENERATE(as<std::string>{}, "b1s1", "b2s1", "b2s1r1");
        auto seq = parse(
            "load {\n"
            "    pdb tests/files/2epe.pdb\n"
            "    saxs tests/files/2epe.dat\n"
            "}\n"
            "symmetry b1 c2\n"
            "split b1 65\n"
            "select " + tag + "\n"
        );
        REQUIRE(seq != nullptr);
        run_elements(*seq);
        auto* rb = seq->_get_rigidbody();
        REQUIRE(rb->molecule.size_body() == 2);

        auto selection = rb->body_selector->next_mask();
        INFO("selected through tag " << tag);
        CHECK(selection.ibody == 0); // the owning fragment, whichever participant was named
        CHECK(selection.iconstraint == -1);
        REQUIRE(selection.mask.target_symmetry.has_value());
        CHECK(selection.mask.target_symmetry.value() == 0);
    }

    SECTION("an unknown symmetry tag is rejected as a parse error") {
        CHECK_THROWS_AS(parse(
            "load {\n"
            "    pdb tests/files/2epe.pdb\n"
            "    saxs tests/files/2epe.dat\n"
            "}\n"
            "symmetry c2\n"
            "select b1s7\n"
        ), sequencer::except::parse_error);

        CHECK_THROWS_AS(parse(
            "load {\n"
            "    pdb tests/files/2epe.pdb\n"
            "    saxs tests/files/2epe.dat\n"
            "}\n"
            "symmetry c2\n"
            "select b1s1r99\n"
        ), sequencer::except::parse_error);
    }

    SECTION("named argument block form still works") {
        auto seq = parse(
            "load {\n"
            "    pdb tests/files/2epe.pdb tests/files/2epe.pdb\n"
            "    saxs tests/files/2epe.dat\n"
            "}\n"
            "select {\n"
            "    point random_body\n"
            "}\n"
        );
        REQUIRE(seq != nullptr);
        run_elements(*seq);
        auto* rb = seq->_get_rigidbody();
        REQUIRE(rb != nullptr);
        REQUIRE(rb->body_selector != nullptr);
    }

    SECTION("random_symmetry and sequential_symmetry restrict selection to symmetry-owning bodies") {
        // shorthand for `select { body random_body|sequential_body, parameters symmetry }` - the matching body
        // strategy restricted to draws that only ever hit a drivable symmetry, so a parameter_generator with only
        // sym_translate/sym_rotate set never wastes a step on a body that has no symmetry of its own to move
        auto token = GENERATE(as<std::string>{}, "random_symmetry", "sequential_symmetry");
        auto seq = parse(
            "load {\n"
            "    pdb tests/files/2epe.pdb\n"
            "    saxs tests/files/2epe.dat\n"
            "}\n"
            "symmetry c2\n"
            "select " + token + "\n"
        );
        REQUIRE(seq != nullptr);
        run_elements(*seq);
        auto* rb = seq->_get_rigidbody();
        REQUIRE(rb != nullptr);
        REQUIRE(rb->body_selector != nullptr);
        CHECK(dynamic_cast<selection::ManualSelect*>(rb->body_selector.get()) == nullptr);

        auto selection = rb->body_selector->next_mask();
        INFO("selected through token " << token);
        CHECK_FALSE(selection.mask.real_translation);
        CHECK_FALSE(selection.mask.real_rotation);
        CHECK(selection.mask.sym_translation);
        CHECK(selection.mask.sym_axis);
        REQUIRE(selection.iconstraint == -1);
    }
}

TEST_CASE_METHOD(SequenceParserSelectFixture, "SequenceParser::BodySelectElement symmetry isolation") {
    auto seq = parse(
        "load {\n"
        "    pdb tests/files/2epe.pdb\n"
        "    saxs tests/files/2epe.dat\n"
        "}\n"
        "symmetry c2\n"
        "symmetry c3\n"
        "select b1s2\n"
    );
    REQUIRE(seq != nullptr);
    run_elements(*seq);
    auto* rb = seq->_get_rigidbody();
    REQUIRE(rb != nullptr);
    REQUIRE(rb->body_selector != nullptr);

    auto& body_params = rb->conformation->absolute_parameters.parameters[0];
    REQUIRE(body_params.symmetry_pars.size() == 2);

    auto translation_before = body_params.translation;
    auto rotation_before = body_params.rotation;
    auto untargeted_before = parameters_of(*body_params.symmetry_pars[0]);
    auto targeted_before = parameters_of(*body_params.symmetry_pars[1]);

    // drive several steps exactly as SimpleController::prepare_step does, minus the chi2 accept/reject
    // gate - the gate would revert every rejected step and make the outcome depend on the fit
    for (int i = 0; i < 5; ++i) {
        auto selection = rb->body_selector->next_mask();
        REQUIRE(selection.iconstraint == -1);
        auto par = rb->parameter_generator->next(selection.ibody);
        selection.mask.apply(par);
        rb->transformer->apply(par, selection.ibody);
    }

    // the targeted symmetry is the only thing that moved: the host body keeps its rigid pose...
    CHECK((body_params.translation - translation_before).magnitude() < 1e-9);
    CHECK((body_params.rotation - rotation_before).magnitude() < 1e-9);

    // ...its other symmetry is frozen...
    CHECK(parameters_of(*body_params.symmetry_pars[0]) == untargeted_before);

    // ...and b1s2 itself is perturbed
    CHECK_FALSE(parameters_of(*body_params.symmetry_pars[1]) == targeted_before);
}

TEST_CASE_METHOD(SequenceParserSelectFixture, "SequenceParser::BodySelectElement symmetry mask split") {
    auto mask_of = [] (const std::string& mask_name) {
        auto seq = parse(
            "load {\n"
            "    pdb tests/files/2epe.pdb\n"
            "    saxs tests/files/2epe.dat\n"
            "}\n"
            "symmetry c2\n"
            "select {\n"
            "    body random_body\n"
            "    parameters " + mask_name + "\n"
            "}\n"
        );
        REQUIRE(seq != nullptr);
        run_elements(*seq); // the parsed strategy is installed when the element runs
        auto* rb = seq->_get_rigidbody();
        REQUIRE(rb != nullptr);
        return rb->body_selector->next_mask().mask;
    };

    SECTION("symmetry_translation activates the offset alone") {
        auto mask = mask_of("symmetry_translation");
        CHECK_FALSE(mask.real_translation);
        CHECK_FALSE(mask.real_rotation);
        CHECK(mask.sym_translation);
        CHECK_FALSE(mask.sym_axis);
    }

    SECTION("symmetry_axis activates the frame orientation alone") {
        auto mask = mask_of("symmetry_axis");
        CHECK_FALSE(mask.real_translation);
        CHECK_FALSE(mask.real_rotation);
        CHECK_FALSE(mask.sym_translation);
        CHECK(mask.sym_axis);
    }

    SECTION("symmetry still activates both") {
        auto mask = mask_of("symmetry");
        CHECK(mask.sym_translation);
        CHECK(mask.sym_axis);
    }

    SECTION("an unknown mask name is rejected") {
        CHECK_THROWS_AS(mask_of("symmetry_sideways"), sequencer::except::parse_error);
    }
}

TEST_CASE_METHOD(SequenceParserSelectFixture, "SequenceParser: every optimization step must have something to move") {
    // b2 only borrows the symmetry owned by b1
    const std::string setup =
        "load {\n"
        "    pdb tests/files/2epe.pdb\n"
        "    saxs tests/files/2epe.dat\n"
        "}\n"
        "symmetry b1 c2\n"
        "split b1 65\n";
    const std::string pose = "parameters {\n    iterations 10\n    translate 1\n}\n";
    const std::string symmetry = "parameters {\n    iterations 10\n    sym_translate 1\n}\n";
    const std::string step = "optimize_once\nend\n";
    auto mask = [] (const std::string& name) {return "select {\n    mask " + name + "\n}\n";};

    SECTION("without a select element, whatever has an amplitude is moved") {
        CHECK_NOTHROW(parse(setup + step));
        CHECK_NOTHROW(parse(setup + pose + step + symmetry + step));

        auto seq = parse(setup + symmetry);
        run_elements(*seq);
        for (int i = 0; i < 20; ++i) {CHECK(seq->_get_rigidbody()->body_selector->next_mask().ibody == 0);}
    }

    SECTION("a mask matching the amplitudes is accepted") {
        CHECK_NOTHROW(parse(setup + pose + mask("real") + step));
        CHECK_NOTHROW(parse(setup + symmetry + mask("symmetry") + step));
        CHECK_NOTHROW(parse(setup + symmetry + "select b1\n" + step));
        CHECK_NOTHROW(parse(setup + symmetry + "select b2s1\n" + step));
    }

    SECTION("a selection with nothing to move in some steps is rejected") {
        auto script = GENERATE_COPY(
            pose + mask("sequential"),
            pose + mask("sequential_real"),
            pose + mask("symmetry"),
            pose + "select b1s1\n",
            pose + "select random_symmetry\n",
            symmetry + mask("random"),
            symmetry + mask("symmetry_axis"),
            symmetry + "select b2\n"
        );
        INFO(script);
        CHECK_THROWS_AS(parse(setup + script + step), sequencer::except::parse_error);
    }

    SECTION("the order of select and parameters does not matter") {
        CHECK_THROWS_AS(parse(setup + mask("real") + symmetry + step), sequencer::except::parse_error);
        CHECK_NOTHROW(parse(setup + mask("real") + symmetry + pose + step));
    }

    SECTION("a combination which no step runs with is accepted") {
        CHECK_NOTHROW(parse(setup + mask("real") + pose + step + symmetry + mask("symmetry") + step));
    }

    SECTION("settings made late in a loop apply to its next iteration") {
        auto body = mask("real") + pose + "loop 2\n" + step + symmetry + "end\n";
        CHECK_THROWS_AS(parse(setup + body), sequencer::except::parse_error);
        CHECK_NOTHROW(parse(setup + mask("real") + pose + "loop 1\n" + step + symmetry + "end\n"));
    }

    SECTION("settings made in a conditional block may or may not apply") {
        CHECK_THROWS_AS(parse(setup + mask("real") + pose + "loop 10\nevery 5\n" + symmetry + "end\n" + step + "end\n"), sequencer::except::parse_error);
        CHECK_THROWS_AS(parse(setup + mask("real") + symmetry + "loop 10\nevery 5\n" + pose + "end\n" + step + "end\n"), sequencer::except::parse_error);
    }

    SECTION("the error names both elements") {
        try {
            parse(setup + symmetry + mask("real") + step);
            FAIL("the script was accepted");
        } catch (const sequencer::except::parse_error& e) {
            std::string message = e.what();
            CHECK(message.find("\"select\" at line 11") != std::string::npos);
            CHECK(message.find("\"parameters\" at line 7") != std::string::npos);
            CHECK(message.find("\"translate\" or \"rotate\"") != std::string::npos);
        }
    }
}
