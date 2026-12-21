#include <catch2/catch_test_macros.hpp>

#include <io/ExistingFile.h>
#include <rigidbody/Rigidbody.h>
#include <rigidbody/constraints/ConstraintManager.h>
#include <rigidbody/constraints/DistanceConstraint.h>
#include <rigidbody/sequencer/Sequencer.h>
#include <rigidbody/sequencer/detail/SequenceParser.h>
#include <settings/All.h>

#include <support/temp_file.h>

using namespace ausaxs;
using namespace ausaxs::data;
using namespace ausaxs::rigidbody;
using namespace ausaxs::rigidbody::sequencer;
using namespace ausaxs::rigidbody::constraints;

struct SequencerElementsFixture {
    SequencerElementsFixture() {
        settings::general::verbose = false;
        settings::molecule::implicit_hydrogens = false;
        settings::grid::min_bins = 250;
    }
};

namespace {
    std::unique_ptr<Sequencer> parse_sequence(const std::string& script) {
        SequenceParser parser;
        return parser.parse_text(script + (script.find("\nloop ") != std::string::npos ? "end\n" : ""));
    }
}

TEST_CASE_METHOD(SequencerElementsFixture, "SequencerElements::ConstraintElement") {
    SECTION("Add distance constraint center mass") {
        REQUIRE_NOTHROW(
            parse_sequence(
                "load {\n"
                "    pdb tests/files/LAR1-2.pdb\n"
                "    saxs tests/files/LAR1-2.dat\n"
                "    split 9 99\n"
                "}\n"
                "constrain {\n"
                "    first b1\n"
                "    second b2\n"
                "    type cm\n"
                "}\n"
            )
        );
    }

    SECTION("Add distance constraint closest") {
        REQUIRE_NOTHROW(
            parse_sequence(
                "load {\n"
                "    pdb tests/files/LAR1-2.pdb\n"
                "    saxs tests/files/LAR1-2.dat\n"
                "    split 9 99\n"
                "}\n"
                "constrain {\n"
                "    first b1\n"
                "    second b2\n"
                "    type bond\n"
                "}\n"
            )
        );
    }
}

// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

struct SequenceParserSymmetryFixture {
    SequenceParserSymmetryFixture() {
        settings::general::verbose = false;
        settings::molecule::implicit_hydrogens = false;
        settings::grid::min_bins = 250;
    }

    static std::unique_ptr<Sequencer> parse(const std::string& content) {
        test::TempFile config(".conf", content);
        SequenceParser parser;
        return parser.parse_file(config);
    }
};

TEST_CASE_METHOD(SequenceParserSymmetryFixture, "SequenceParser::ConstraintElement real-real") {
    auto seq = parse(
        "load {\n"
        "    pdb tests/files/SASDJG5_single.pdb tests/files/SASDJG5_single.pdb\n"
        "    saxs tests/files/SASDJG5.dat\n"
        "}\n"
        "constrain {\n"
        "    body1 b1\n"
        "    body2 b2\n"
        "    type attract\n"
        "    distance 30\n"
        "}\n"
    );
    REQUIRE(seq != nullptr);
    auto* rb = seq->_get_rigidbody();
    REQUIRE(rb != nullptr);
    // non_discoverable_constraints[0] is the pre-added OverlapConstraint; ours is at the back
    REQUIRE(rb->constraints->non_discoverable_constraints.size() >= 2);
    auto* c = dynamic_cast<DistanceConstraint*>(rb->constraints->non_discoverable_constraints.back().get());
    REQUIRE(c != nullptr);

    SECTION("the anchors reference the two distinct bodies") {
        CHECK(c->get_anchor1().body.body == 0);
        CHECK(c->get_anchor2().body.body == 1);
    }

    SECTION("both anchors are on real (non-symmetry) bodies") {
        CHECK((c->get_anchor1().body.symmetry == -1 && c->get_anchor1().body.replica == 0));
        CHECK((c->get_anchor2().body.symmetry == -1 && c->get_anchor2().body.replica == 0));
    }
}

TEST_CASE_METHOD(SequenceParserSymmetryFixture, "SequenceParser::ConstraintElement real-symmetry") {
    auto seq = parse(
        "load {\n"
        "    pdb tests/files/SASDJG5_single.pdb\n"
        "    saxs tests/files/SASDJG5.dat\n"
        "}\n"
        "symmetry c2\n"
        "constrain {\n"
        "    body1 b1s1\n"
        "    body2 b1\n"
        "    type attract\n"
        "    distance 30\n"
        "}\n"
    );
    REQUIRE(seq != nullptr);
    auto* rb = seq->_get_rigidbody();
    REQUIRE(rb != nullptr);
    REQUIRE(rb->constraints->non_discoverable_constraints.size() >= 2);
    auto* c = dynamic_cast<DistanceConstraint*>(rb->constraints->non_discoverable_constraints.back().get());
    REQUIRE(c != nullptr);

    SECTION("both constrained atoms belong to body 0") {
        CHECK(c->get_anchor1().body.body == 0);
        CHECK(c->get_anchor2().body.body == 0);
    }

    SECTION("the first anchor tracks the first symmetry, first replica") {
        CHECK((c->get_anchor1().body.symmetry == 0 && c->get_anchor1().body.replica == 1));
    }

    SECTION("the second anchor is on a real (non-symmetry) body") {
        CHECK((c->get_anchor2().body.symmetry == -1 && c->get_anchor2().body.replica == 0));
    }
}

TEST_CASE_METHOD(SequenceParserSymmetryFixture, "SequenceParser::ConstraintElement symmetry-symmetry") {
    auto seq = parse(
        "load {\n"
        "    pdb tests/files/SASDJG5_single.pdb tests/files/SASDJG5_single.pdb\n"
        "    saxs tests/files/SASDJG5.dat\n"
        "}\n"
        "symmetry b1 c2\n"
        "symmetry b2 c2\n"
        "constrain {\n"
        "    body1 b1s1\n"
        "    body2 b2s1\n"
        "    type attract\n"
        "    distance 50\n"
        "}\n"
    );
    REQUIRE(seq != nullptr);
    auto* rb = seq->_get_rigidbody();
    REQUIRE(rb != nullptr);
    REQUIRE(rb->constraints->non_discoverable_constraints.size() >= 2);
    auto* c = dynamic_cast<DistanceConstraint*>(rb->constraints->non_discoverable_constraints.back().get());
    REQUIRE(c != nullptr);

    SECTION("body indices reference the two distinct bodies") {
        CHECK(c->get_anchor1().body.body == 0);
        CHECK(c->get_anchor2().body.body == 1);
    }

    SECTION("both anchors track the first symmetry, first replica of their respective bodies") {
        CHECK((c->get_anchor1().body.symmetry == 0 && c->get_anchor1().body.replica == 1));
        CHECK((c->get_anchor2().body.symmetry == 0 && c->get_anchor2().body.replica == 1));
    }
}
