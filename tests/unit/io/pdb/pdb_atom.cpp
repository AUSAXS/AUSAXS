#include <catch2/catch_test_macros.hpp>

#include <io/pdb/PDBAtom.h>
#include <io/pdb/PDBWater.h>

#include <cmath>

using namespace ausaxs;
using namespace ausaxs::io::pdb;

TEST_CASE("PDBAtom::PDBAtom") {
    SECTION("Vector3<double>, double, std::string&, std::string&, int") {
        PDBAtom a1({3, 0, 5}, 2, constants::atom_t::He, "LYS", 3);

        CHECK(a1.serial == 3);
        CHECK(a1.resName == "LYS");
        CHECK(a1.coordinates() == Vector3<double>{3, 0, 5});
        CHECK(a1.occupancy == 2);
        CHECK(a1.element == constants::atom_t::He);
        CHECK(a1.is_water() == false);
    }

    SECTION("int, std::string&, std::string&, std::string&, int, std::string&, Vector3<double>, double, double, std::string&, std::string&") {
        PDBAtom a1(15, "CA", "altLoc", "GLY", 'X', 3, "iCode", Vector3<double>{0, 1, 2}, 2.5, 3.5, constants::atom_t::He, "2-");

        CHECK(a1.serial == 15);
        CHECK(a1.name == "CA");
        CHECK(a1.altLoc == "altLoc");
        CHECK(a1.resName == "GLY");
        CHECK(a1.chainID == 'X');
        CHECK(a1.resSeq == 3);
        CHECK(a1.iCode == "iCode");
        CHECK(a1.coordinates() == Vector3<double>{0, 1, 2});
        CHECK(a1.occupancy == 2.5);
        CHECK(a1.tempFactor == 3.5);
        CHECK(a1.element == constants::atom_t::He);
        CHECK(a1.charge == "2-");
        CHECK(a1.is_water() == false);
    }    
}

TEST_CASE("PDBAtom::get_type") {
    SECTION("PDBAtom") {
        PDBAtom a1({3, 0, 5}, 2, constants::atom_t::He, "resName", 3);
        CHECK(a1.get_type() == RecordType::ATOM);
    }
    SECTION("PDBWater") {
        PDBWater w1 = PDBWater::create_new_water(Vector3<double>{1, 2, 3});
        CHECK(w1.get_type() == RecordType::WATER);
    }
}

TEST_CASE("PDBAtom::parse_pdb") {
    SECTION("atom") {
        std::string line = "ATOM      1  N   GLY A   1       1.000   2.000   3.000  1.00  0.00           N  ";
        PDBAtom a1; a1.parse_pdb(line);
        CHECK(a1.serial == 1);
        CHECK(a1.name == "N");
        CHECK(a1.altLoc.empty());
        CHECK(a1.resName == "GLY");
        CHECK(a1.chainID == 'A');
        CHECK(a1.resSeq == 1);
        CHECK(a1.iCode == " ");
        CHECK(a1.coordinates() == Vector3<double>{1, 2, 3});
        CHECK(a1.occupancy == 1);
        CHECK(a1.tempFactor == 0);
        CHECK(a1.element == constants::atom_t::N);
        CHECK(a1.charge == "  ");
        CHECK(a1.is_water() == false);
    }

    SECTION("hetatm") {
        std::string line = "HETATM    2  C   LYS B   2       5.000   4.000   2.000  0.50  0.50           C  ";
        PDBAtom a1; a1.parse_pdb(line);
        CHECK(a1.serial == 2);
        CHECK(a1.name == "C");
        CHECK(a1.altLoc.empty());
        CHECK(a1.resName == "LYS");
        CHECK(a1.chainID == 'B');
        CHECK(a1.resSeq == 2);
        CHECK(a1.iCode == " ");
        CHECK(a1.coordinates() == Vector3<double>{5, 4, 2});
        CHECK(a1.occupancy == 0.5);
        CHECK(a1.tempFactor == 0.5);
        CHECK(a1.element == constants::atom_t::C);
        CHECK(a1.charge == "  ");
        CHECK(a1.is_water() == false);
    }

    SECTION("custom") {
        std::string line = "ATOM      1  CB  ARG A 129         2.1     3.2     4.3  0.50 42.04           C ";
        PDBAtom a; a.parse_pdb(line);
        CHECK(a.serial == 1);
        CHECK(a.name == "CB");
        CHECK(a.altLoc.empty());
        CHECK(a.resName == "ARG");
        CHECK(a.chainID == 'A');
        CHECK(a.resSeq == 129);
        CHECK(a.iCode == " ");
        CHECK(a.coordinates() == Vector3<double>{2.1, 3.2, 4.3});
        CHECK(a.occupancy == 0.5);
        CHECK(a.tempFactor == 42.04);
        CHECK(a.element == constants::atom_t::C);
        CHECK(a.charge == "  ");
        CHECK(a.get_recName() == "ATOM  ");
    }

    SECTION("four-character residue name") {
        // CHARMM and NAMD write the name into columns 18-21
        PDBAtom a; a.parse_pdb("ATOM      1  OH2 TIP3W   1      30.117  29.049  34.879  1.00  0.00           O  ");
        CHECK(a.resName == "TIP3");
        CHECK(a.chainID == 'W');
        CHECK(a.resSeq == 1);

        // the readers map force-field water names onto HOH
        normalize_water_name(a.resName);
        CHECK(a.resName == "HOH");
        CHECK(a.is_water());
    }

    SECTION("serial and residue number past the column width") {
        // VMD writes hexadecimal past 99999 atoms, then stars; the atom is still read
        PDBAtom a; a.parse_pdb("ATOM  186a0  CA  GLY A****       1.000   2.000   3.000  1.00  0.00           C  ");
        CHECK(a.coords == Vector3<double>(1, 2, 3));
        CHECK(a.serial == 0);
        CHECK(a.resSeq == 0);

        PDBAtom b; b.parse_pdb("ATOM  *****  OH2 TIP3W****      30.117  29.049  34.879  1.00  0.00           O  ");
        CHECK(b.coords == Vector3<double>(30.117, 29.049, 34.879));
        CHECK(b.resSeq == 0);
    }

    SECTION("inferred element") {
        auto element = [] (const std::string& line) {PDBAtom a; a.parse_pdb(line); return a.element;};
        CHECK(element("ATOM  66661  ZN   ZN   354     121.330  83.600  67.660  1.00  0.00") == constants::atom_t::Zn);
        CHECK(element("ATOM   5837  NA   NA  6762      89.650  30.700 102.880  1.00  0.00") == constants::atom_t::Na);
        CHECK(element("ATOM   6546  CL   CL  7471     146.570 135.820 117.410  1.00  0.00") == constants::atom_t::Cl);
        CHECK(element("ATOM   6600  CA   CA  7500      10.000  20.000  30.000  1.00  0.00") == constants::atom_t::Ca);
        CHECK(element("ATOM      5  CA  MET     1     134.950 108.540  66.370  1.00  0.00") == constants::atom_t::C);
        CHECK(element("ATOM      2  H1  MET     1     133.190 108.790  65.250  1.00  0.00") == constants::atom_t::H);
    }
}

TEST_CASE("PDBAtom::as_pdb") {
    SECTION("parse and as_pdb") {
        auto roundtrip = [] (const std::string& record) {
            PDBAtom a1; a1.parse_pdb(record);
            PDBAtom a2; a2.parse_pdb(a1.as_pdb());
            CHECK(a1.equals_content(a2));
        };

        roundtrip("ATOM      1  N   GLY A   1     1.00000 2.00000 3.000001.00000.0000           N  ");

        // a coordinate below -100 or beyond 1000 needs all eight columns of its field to keep its last decimal
        roundtrip("ATOM      2  CA  ARG A   1    -123.4561234.567 -99.999  1.00 20.00           C  ");

        // a four-character residue name fills column 21 instead of shifting the fields after it
        roundtrip("ATOM      3  P   POPCL   1       1.000   2.000   3.000  1.00  0.00           P  ");
        PDBAtom a; a.parse_pdb("ATOM      3  P   POPCL   1       1.000   2.000   3.000  1.00  0.00           P  ");
        auto record = a.as_pdb();
        CHECK(record.size() == 81);
        CHECK(record.substr(17, 5) == "POPCL");
    }

    SECTION("atom name is aligned on the element symbol") {
        // the name occupies columns 13-16, with the element symbol right-justified within columns 13-14. A single-character symbol therefore leaves column 13
        // blank, unless the name is long enough to fill the field on its own.
        auto name_field = [] (const std::string& name, constants::atom_t element) {
            auto record = PDBAtom(1, name, "", "UNK", 'A', 1, "", Vector3<double>{0, 0, 0}, 1, 1, element, "").as_pdb();
            CHECK(record.size() == 81); // 80 columns plus the newline; an unaligned name shifts every field after it
            return record.substr(12, 4);
        };

        CHECK(name_field("N",    constants::atom_t::N)  == " N  ");
        CHECK(name_field("CA",   constants::atom_t::C)  == " CA ");   // alpha carbon, not calcium
        CHECK(name_field("CH2",  constants::atom_t::C)  == " CH2");
        CHECK(name_field("HG11", constants::atom_t::H)  == "HG11");   // fills the field
        CHECK(name_field("FE",   constants::atom_t::Fe) == "FE  ");   // two-character symbol starts in column 13
    }
}

TEST_CASE("PDBAtom::coordinates") {
    PDBAtom a1({1, 2, 3}, 1, constants::atom_t::N, "GLY", 1);
    CHECK(a1.coordinates() == Vector3<double>{1, 2, 3});
    
    a1.coordinates() = Vector3<double>{4, 5, 6};
    CHECK(a1.coordinates() == Vector3<double>{4, 5, 6});
}

TEST_CASE("PDBAtom::get_recName") {
    PDBAtom a1;
    CHECK(a1.get_recName() == "ATOM  ");
}

TEST_CASE("PDBAtom::Z") {
    SECTION("H") {
        PDBAtom a1;
        a1.set_element("H");
        CHECK(a1.Z() == 1);
    }

    SECTION("C") {
        PDBAtom a1;
        a1.set_element("C");
        CHECK(a1.Z() == 6);
    }
}

TEST_CASE("PDBAtom::operator<") {
    PDBAtom a1;
    PDBAtom a2;
    a1.serial = 1;
    a2.serial = 2;
    CHECK(a1 < a2);
    
    a2.serial = 1;
    CHECK(!(a1 < a2));
}

TEST_CASE("PDBAtom::operator==") {
    PDBAtom a1;
    PDBAtom a2;
    CHECK(!(a1 == a2));

    PDBAtom a3;
    CHECK(!(a1 == a3));
}

TEST_CASE("PDBAtom::equals_content") {
    SECTION("simple") {
        PDBAtom a1;
        PDBAtom a2;
        CHECK(a1.equals_content(a2));

        a1.serial = 5;
        CHECK(!a1.equals_content(a2));

        a2.serial = 5;
        CHECK(a1.equals_content(a2));
    }

    SECTION("complex") {
        std::string line = "ATOM      1  N   GLY A   1      11.000  12.000  13.000  1.00  0.00           N  ";
        PDBAtom a1; a1.parse_pdb(line);
        PDBAtom a2; a2.parse_pdb(line);
        CHECK(a1.equals_content(a2));

        a1.serial = 5;
        CHECK(!a1.equals_content(a2));

        a2.serial = 5;
        CHECK(a1.equals_content(a2));
    }
}

TEST_CASE("PDBAtom::set_element") {
    PDBAtom a1;
    a1.set_element("C");
    CHECK(a1.element == constants::atom_t::C);
    
    a1.set_element(constants::atom_t::N);
    CHECK(a1.element == constants::atom_t::N);
}

TEST_CASE("PDBAtom::distance") {
    SECTION("simple") {
        PDBAtom a1({0, 0, 0}, 1, constants::atom_t::N, "GLY", 1);
        PDBAtom a2({1, 0, 0}, 2, constants::atom_t::C, "GLY", 1);
        CHECK(a1.coordinates().distance(a2.coordinates()) == 1);
    }

    SECTION("complex") {
        PDBAtom a1({0, 0, 0}, 1, constants::atom_t::N, "GLY", 1);
        PDBAtom a2({1, 0, 0}, 2, constants::atom_t::C, "GLY", 1);
        PDBAtom a3({1, 1, 0}, 3, constants::atom_t::O, "GLY", 1);
        CHECK(a1.coordinates().distance(a2.coordinates()) == 1);
        CHECK(a1.coordinates().distance(a3.coordinates()) == std::sqrt(2));
    }
}

TEST_CASE("PDBAtom::translate") {
    SECTION("simple") {
        PDBAtom a1({0, 0, 0}, 1, constants::atom_t::N, "GLY", 1);
        a1.coordinates() += Vector3{1, 2, 3};
        CHECK(a1.coordinates() == Vector3{1, 2, 3});
    }

    SECTION("complex") {
        PDBAtom a1({0, 0, 0}, 1, constants::atom_t::N, "GLY", 1);
        a1.coordinates() += Vector3{1, 2, 3};
        CHECK(a1.coordinates() == Vector3<double>{1, 2, 3});
        a1.coordinates() += Vector3{1, 2, 3};
        CHECK(a1.coordinates() == Vector3<double>{2, 4, 6});
    }
}

TEST_CASE("PDBAtom: operators") {
    PDBAtom a1({3, 0, 5}, 2, constants::atom_t::He, "", 3);
    PDBAtom a2 = a1;
    REQUIRE(a1 == a2);
    REQUIRE(a1.equals_content(a2));

    a2 = PDBAtom({0, 4, 1}, 2, constants::atom_t::He, "", 2);
    REQUIRE(a1 != a2);
    REQUIRE(!a1.equals_content(a2));
    REQUIRE(a2 < a1);

    PDBWater w1 = PDBWater({3, 0, 5}, 2, constants::atom_t::He, "", 3);
    PDBWater w2 = w1;
    REQUIRE(w1 == w2);

    w2 = PDBAtom({0, 4, 1}, 2, constants::atom_t::He, "", 2);
    REQUIRE(w1 != w2);
    REQUIRE(w2 < w1);
}
