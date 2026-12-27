// Exercises rigidbody_get_preview_structure through the C API, as the GUI's structure preview does.

#include <api/pyausaxs/api_rigidbody.h>
#include <catch2/catch_test_macros.hpp>

#include <cmath>
#include <string>

namespace {
    struct Preview {
        double *x, *y, *z;
        int *body, *copy, *residue, *is_ca, *constraints;
        int n_atoms = 0, n_constraints = 0;
    };

    Preview preview(const std::string& script) {
        int status = 0;
        int rb = rigidbody_load_script(script.c_str(), &status);
        REQUIRE(status == 0);
        Preview p;
        rigidbody_get_preview_structure(
            rb, &p.x, &p.y, &p.z, &p.body, &p.copy, &p.residue, &p.is_ca, &p.n_atoms, &p.constraints, &p.n_constraints, &status
        );
        REQUIRE(status == 0);
        return p;
    }

    std::string load(const std::string& setup) {
        return "load {\n pdb tests/files/SASDJG5_single.pdb\n saxs tests/files/SASDJG5.dat\n}\n" + setup;
    }
}

TEST_CASE("rigidbody_get_preview_structure: a constraint onto a symmetry replica points into that replica's copy") {
    // endpoints are indexed into the explicit structure [original, copy 1, copy 2, ...]; a replica endpoint is measured on the replica's
    // image of its atom, so it must land in the replica's block, not on the same atom of copy 0
    SECTION("c3, cm b1s1r2 -> b1") {
        auto p = preview(load("symmetry c3\nconstrain {\n body1 b1s1r2\n body2 b1\n type cm\n}\n"));
        REQUIRE(p.n_constraints == 1);
        int i1 = p.constraints[0], i2 = p.constraints[1];
        int na = p.n_atoms/3;
        CHECK(p.constraints[2] == 1);
        CHECK(p.copy[i1] == 2);
        CHECK(p.copy[i2] == 0);
        CHECK(i1 - i2 == 2*na); // the same representative atom, seen in the second replica
    }

    SECTION("c2 + c3, repel b1s2r1 -> b1") {
        auto p = preview(load("symmetry c2\nsymmetry c3\nconstrain {\n body1 b1s2r1\n body2 b1\n type repel\n distance 50\n}\n"));
        REQUIRE(p.n_constraints == 1);
        int i1 = p.constraints[0], i2 = p.constraints[1];
        CHECK(p.copy[i1] == 2); // c2 contributes copy 1, so the first c3 replica is copy 2
        CHECK(p.copy[i2] == 0);
    }

    SECTION("shipped symmetry.conf draws a non-degenerate tether") {
        auto p = preview(
            "load {\n pdb tests/files/SASDJG5_single.pdb\n saxs tests/files/SASDJG5.dat\n}\n"
            "symmetry c2\nconstrain {\n body1 b1s1\n body2 b1\n type attract\n distance 30\n}\n"
        );
        REQUIRE(p.n_constraints == 1);
        int i1 = p.constraints[0], i2 = p.constraints[1];
        double d = std::hypot(p.x[i1] - p.x[i2], p.y[i1] - p.y[i2], p.z[i1] - p.z[i2]);
        CHECK(p.copy[i1] == 1);
        CHECK(d > 10);
    }
}
