#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <constants/Constants.h>
#include <data/Molecule.h>
#include <io/detail/structure/CIFReader.h>
#include <io/detail/structure/PDBReader.h>
#include <residue/ResidueStorage.h>
#include <residue/detail/Residue.h>
#include <residue/detail/ResidueMap.h>
#include <settings/All.h>

#include <support/temp_file.h>

#include <string>
#include <vector>

using namespace ausaxs;
using namespace data;

TEST_CASE("CIFReader::read") {
    settings::general::verbose = false;

    std::string content =
        "loop_\n"
        "_atom_site.group_PDB\n"
        "_atom_site.id\n"
        "_atom_site.type_symbol\n"
        "_atom_site.label_atom_id\n"
        "_atom_site.label_alt_id\n"
        "_atom_site.label_comp_id\n"
        "_atom_site.label_asym_id\n"
        "_atom_site.label_entity_id\n"
        "_atom_site.label_seq_id\n"
        "_atom_site.pdbx_PDB_ins_code\n"
        "_atom_site.Cartn_x\n"
        "_atom_site.Cartn_y\n"
        "_atom_site.Cartn_z\n"
        "_atom_site.occupancy\n"
        "_atom_site.B_iso_or_equiv\n"
        "_atom_site.pdbx_formal_charge\n"
        "_atom_site.auth_seq_id\n"
        "_atom_site.auth_comp_id\n"
        "_atom_site.auth_asym_id\n"
        "_atom_site.auth_atom_id\n"
        "_atom_site.pdbx_PDB_model_num\n"
        "_atom_site.calc_flag\n"
        "ATOM   1    N N   . SER A 1 1   ? -32.928 -5.043  -33.904 0.100 45.216  0 1   SER AAA N   1 ?\n"
        "ATOM   2    C CA  . SER A 1 1   ? -32.489 -6.122  -32.994 0.200 46.910  0 1   SER AAA CA  1 ?\n"
        "ATOM   3    C C   . SER A 1 1   ? -30.974 -6.329  -33.145 0.300 46.121  0 1   SER AAA C   1 ?\n"
        "ATOM   4    O O   . SER A 1 1   ? -30.318 -5.462  -33.746 0.400 50.538  0 1   SER AAA O   1 ?\n"
        "#\n";
    test::TempFile path(".cif", content);

    // check CIF io
    auto protein = io::detail::cif::read(path);
    auto atoms = protein.atoms;
    REQUIRE(atoms.size() == 4);
    REQUIRE(atoms[0].serial == 1);
    REQUIRE(atoms[0].coordinates().x() == -32.928);
    REQUIRE(atoms[0].coordinates().y() == -5.043);
    REQUIRE(atoms[0].coordinates().z() == -33.904);
    REQUIRE(atoms[0].occupancy == 0.1);
    REQUIRE(atoms[0].element == constants::atom_t::N);
    REQUIRE(atoms[0].resName == "SER");
    REQUIRE(atoms[0].resSeq == 1);
    REQUIRE(atoms[0].chainID == 'A');
    REQUIRE(atoms[0].tempFactor == 45.216);

    REQUIRE(atoms[1].serial == 2);
    REQUIRE(atoms[1].coordinates().x() == -32.489);
    REQUIRE(atoms[1].coordinates().y() == -6.122);
    REQUIRE(atoms[1].coordinates().z() == -32.994);
    REQUIRE(atoms[1].occupancy == 0.2);
    REQUIRE(atoms[1].element == constants::atom_t::C);
    REQUIRE(atoms[1].resName == "SER");
    REQUIRE(atoms[1].resSeq == 1);
    REQUIRE(atoms[1].chainID == 'A');
    REQUIRE(atoms[1].tempFactor == 46.910);

    REQUIRE(atoms[2].serial == 3);
    REQUIRE(atoms[2].coordinates().x() == -30.974);
    REQUIRE(atoms[2].coordinates().y() == -6.329);
    REQUIRE(atoms[2].coordinates().z() == -33.145);
    REQUIRE(atoms[2].occupancy == 0.3);
    REQUIRE(atoms[2].element == constants::atom_t::C);
    REQUIRE(atoms[2].resName == "SER");
    REQUIRE(atoms[2].resSeq == 1);
    REQUIRE(atoms[2].chainID == 'A');
    REQUIRE(atoms[2].tempFactor == 46.121);

    REQUIRE(atoms[3].serial == 4);
    REQUIRE(atoms[3].coordinates().x() == -30.318);
    REQUIRE(atoms[3].coordinates().y() == -5.462);
    REQUIRE(atoms[3].coordinates().z() == -33.746);
    REQUIRE(atoms[3].occupancy == 0.4);
    REQUIRE(atoms[3].element == constants::atom_t::O);
    REQUIRE(atoms[3].resName == "SER");
    REQUIRE(atoms[3].resSeq == 1);
    REQUIRE(atoms[3].chainID == 'A');
    REQUIRE(atoms[3].tempFactor == 50.538);
}

TEST_CASE("CIFReader: file residues") {
    settings::general::verbose = false;
    settings::molecule::allow_unknown_residues = true;

    auto residues = io::detail::cif::read_residue("tests/files/3sba.cif");
    SECTION("are used when reading the CIF") {
        data::Molecule cif("tests/files/3sba.cif");
    }
    SECTION("agree with the definitions used for the PDB") {
        data::Molecule pdb("tests/files/3sba.pdb");
    }
    SECTION("give ions no hydrogens") {
        for (const auto& residue : residues) {
            if (residue.get_atoms().size() != 1) {continue;}
            const auto& ion = residue.get_atoms().front();
            INFO("Ion: " << residue.get_name());
            CHECK(residue.to_map().get(ion.name, ion.atom) == 0);
        }
    }

    // the storage holds the definitions in their pH 7 state. insert all before the first lookup, which adds the master definitions of the rest
    residue::ResidueStorage ccd;
    for (const auto& residue : residues) {ccd.insert_ccd(residue.get_name(), residue.to_map());}
    for (const auto& residue : residues) {
        auto& loaded = constants::hydrogen_atoms::residues.get(residue.get_name());
        auto& expected = ccd.get(residue.get_name());
        for (const auto& [atom, num] : expected.get_backing_map()) {
            INFO("Residue: " << residue.get_name() << " Atom: " << atom.name << " (" << constants::symbols::to_string(atom.atom) << ")");
            REQUIRE(loaded.get(atom) == num);
        }
    }
}

TEST_CASE("CIFReader::read_residue: metal-coordination CCD files") {
    settings::general::verbose = false;

    // newer CCD files (e.g. HEM, COH) carry "_pdbx_chem_comp_atom_coordination", which contains "_chem_comp_atom",
    // and COH has quoted legacy fixed-column alternate names with spaces ("N A"), which are the same as the main names ("NA") once normalized
    std::string content =
        "data_MOH\n"
        "#\n"
        "_chem_comp.id MOH\n"
        "_chem_comp.name METHANOL\n"
        "#\n"
        "loop_\n"
        "_chem_comp_atom.comp_id\n"
        "_chem_comp_atom.atom_id\n"
        "_chem_comp_atom.alt_atom_id\n"
        "_chem_comp_atom.type_symbol\n"
        "MOH C   C   C\n"
        "MOH OA  \"O A\" O\n"
        "MOH H1  H1  H\n"
        "MOH H2  H2  H\n"
        "MOH H3  H3  H\n"
        "MOH HO  HO  H\n"
        "#\n"
        "loop_\n"
        "_chem_comp_bond.comp_id\n"
        "_chem_comp_bond.atom_id_1\n"
        "_chem_comp_bond.atom_id_2\n"
        "_chem_comp_bond.value_order\n"
        "MOH C OA SING\n"
        "MOH C H1 SING\n"
        "MOH C H2 SING\n"
        "MOH C H3 SING\n"
        "MOH OA HO SING\n"
        "#\n"
        "loop_\n"
        "_pdbx_chem_comp_atom_coordination.geometry_id\n"
        "_pdbx_chem_comp_atom_coordination.comp_id\n"
        "_pdbx_chem_comp_atom_coordination.atom_id\n"
        "1 MOH OA\n"
        "#\n"
        "loop_\n"
        "_pdbx_chem_comp_atom_coordination_sphere.id\n"
        "_pdbx_chem_comp_atom_coordination_sphere.comp_id\n"
        "1 MOH\n"
        "#\n";
    test::TempFile path(".cif", content);

    auto residues = io::detail::cif::read_residue(path);
    REQUIRE(residues.size() == 1);
    REQUIRE(residues[0].get_name() == "MOH");
    REQUIRE(residues[0].get_atoms().size() == 6);

    auto map = residues[0].to_map();
    CHECK(map.get("C", constants::atom_t::C) == 3);
    CHECK(map.get("OA", constants::atom_t::O) == 1);
    CHECK(map.get_backing_map().size() == 2); // "O A" adds no entry of its own
}

TEST_CASE("CIFReader::read_residue: only a backbone N gives up a hydrogen") {
    settings::general::verbose = false;

    // nitrate has an atom named N, but no peptide bond
    std::string content =
        "data_NO3\n"
        "loop_\n"
        "_chem_comp_atom.comp_id\n"
        "_chem_comp_atom.atom_id\n"
        "_chem_comp_atom.alt_atom_id\n"
        "_chem_comp_atom.type_symbol\n"
        "NO3 N  N  N\n"
        "NO3 O1 O1 O\n"
        "NO3 O2 O2 O\n"
        "NO3 O3 O3 O\n"
        "#\n"
        "loop_\n"
        "_chem_comp_bond.comp_id\n"
        "_chem_comp_bond.atom_id_1\n"
        "_chem_comp_bond.atom_id_2\n"
        "_chem_comp_bond.value_order\n"
        "NO3 N O1 DOUB\n"
        "NO3 N O2 SING\n"
        "NO3 N O3 SING\n"
        "#\n";
    test::TempFile path(".cif", content);

    auto residues = io::detail::cif::read_residue(path);
    REQUIRE(residues.size() == 1);
    CHECK(residues[0].to_map().get("N", constants::atom_t::N) == 0);
}

TEST_CASE("CIFReader::read: crystal file") {
    settings::general::verbose = false;

    io::ExistingFile path("tests/files/Ag_crystal.cif");
    auto crystal = io::detail::cif::read(path);
    auto atoms = crystal.atoms;
    REQUIRE(atoms.size() == 201);

    double a = 26.3448, b = 26.3448, c = 26.3448;
    REQUIRE(atoms[0].element == constants::atom_t::Ag);
    REQUIRE_THAT(atoms[0].coordinates().x(), Catch::Matchers::WithinAbsMatcher(0.194097*a, 1e-3));
    REQUIRE_THAT(atoms[0].coordinates().y(), Catch::Matchers::WithinAbsMatcher(0.424123*b, 1e-3));
    REQUIRE_THAT(atoms[0].coordinates().z(), Catch::Matchers::WithinAbsMatcher(0.424123*c, 1e-3));

    REQUIRE(atoms[1].element == constants::atom_t::Ag);
    REQUIRE_THAT(atoms[1].coordinates().x(), Catch::Matchers::WithinAbsMatcher(0.269368*a, 1e-3));
    REQUIRE_THAT(atoms[1].coordinates().y(), Catch::Matchers::WithinAbsMatcher(0.346183*b, 1e-3));
    REQUIRE_THAT(atoms[1].coordinates().z(), Catch::Matchers::WithinAbsMatcher(0.422698*c, 1e-3));
}

TEST_CASE("CIFReader::read: previously broken files") {
    settings::general::verbose = false;

    SECTION("6LYZ.cif") {
        io::ExistingFile path("tests/files/6LYZ.cif");
        auto structure = io::detail::cif::read(path);
        REQUIRE(structure.atoms.size() == 1001);
    }
}

TEST_CASE("CIFReader: compare with PDB") {
    settings::general::verbose = false;

    auto cif1 = io::detail::cif::read("tests/files/3sba.cif");
    auto cif2 = io::detail::cif::read("tests/files/7xb3.cif");
    auto cif3 = io::detail::cif::read("tests/files/168l.cif");

    auto pdb1 = io::detail::pdb::read("tests/files/3sba.pdb");
    auto pdb2 = io::detail::pdb::read("tests/files/7xb3.pdb");
    auto pdb3 = io::detail::pdb::read("tests/files/168l.pdb");

    auto compare_atoms = [] (std::vector<io::pdb::PDBAtom>& a1, std::vector<io::pdb::PDBAtom>& a2) {
        REQUIRE(a1.size() == a2.size());
        int chain = 0;
        char chainID = a2[0].chainID;
        for (int i = 0; i < static_cast<int>(a1.size()); i++) {
            // if the chainID changes, the PDB file may or may not have a TER record, thus shifting all following serials by one
            if (a2[i].chainID != chainID) {
                // check if the PDB atom is shifted relative to the CIF file
                if (a2[i].serial-chain != a1[i].serial) {
                    // if so, increment the chain shift (this is typically the case for new ATOM chains)
                    chain++;
                }
                // otherwise, just update the chainID (this is typically the case for HETATM)
                chainID = a2[i].chainID;
            }
            a2[i].serial -= chain; // account for the chain shift

            REQUIRE(a1[i].serial == a2[i].serial);
            REQUIRE_THAT(a1[i].coordinates().x(), Catch::Matchers::WithinAbsMatcher(a2[i].coordinates().x(), 1e-2));
            REQUIRE_THAT(a1[i].coordinates().y(), Catch::Matchers::WithinAbsMatcher(a2[i].coordinates().y(), 1e-2));
            REQUIRE_THAT(a1[i].coordinates().z(), Catch::Matchers::WithinAbsMatcher(a2[i].coordinates().z(), 1e-2));
            REQUIRE_THAT(a1[i].occupancy, Catch::Matchers::WithinAbs(a2[i].occupancy, 1e-2));
            REQUIRE_THAT(a1[i].tempFactor, Catch::Matchers::WithinAbs(a2[i].tempFactor, 1e-2));
            REQUIRE(a1[i].element == a2[i].element);
            REQUIRE(a1[i].resName == a2[i].resName);
            REQUIRE(a1[i].resSeq == a2[i].resSeq);
            REQUIRE(a1[i].chainID == a2[i].chainID);
            REQUIRE(a1[i].altLoc == a2[i].altLoc);
        }
    };

    compare_atoms(cif1.atoms, pdb1.atoms);
    compare_atoms(cif2.atoms, pdb2.atoms);
    compare_atoms(cif3.atoms, pdb3.atoms);
}

TEST_CASE("CIFReader::read does not disable implicit hydrogens for later structures") {
    settings::general::verbose = false;
    settings::molecule::implicit_hydrogens = true;

    Molecule before("tests/files/2epe.pdb");
    double expected = before.get_total_atomic_charge();

    Molecule crystal("tests/files/Ag_crystal.cif");
    double crystal_charge = crystal.get_total_atomic_charge();
    REQUIRE(settings::molecule::implicit_hydrogens);

    Molecule after("tests/files/2epe.pdb");
    REQUIRE_THAT(after.get_total_atomic_charge(), Catch::Matchers::WithinRel(expected, 1e-12));

    // and the label-less structure itself must still be read without implicit hydrogens
    Molecule crystal2("tests/files/Ag_crystal.cif");
    REQUIRE_THAT(crystal2.get_total_atomic_charge(), Catch::Matchers::WithinRel(crystal_charge, 1e-12));
}