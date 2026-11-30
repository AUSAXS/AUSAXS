// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#include <io/detail/structure/PDBReader.h>

#include <constants/Constants.h>
#include <io/ExistingFile.h>
#include <io/pdb/PDBAtom.h>
#include <io/pdb/PDBWater.h>
#include <io/pdb/Terminate.h>
#include <settings/GeneralSettings.h>
#include <settings/MoleculeSettings.h>
#include <utility/Console.h>
#include <utility/StringUtils.h>

#include <algorithm>
#include <fstream>
#include <set>

using namespace ausaxs;
using namespace ausaxs::io::pdb;

namespace {
    auto parse_single_file = [] (const io::ExistingFile& file, io::pdb::PDBStructure& collection) -> void {
        // check if file was succesfully opened
        std::ifstream input(file);
        if (!input.is_open()) {throw except::io_error("PDBReader::read: Could not open file \"" + file.str() + "\"");}

        int hydrogens_found = 0;
        int deuterium_found = 0;
        std::set<std::string> unknown_records;
        std::string line;
        while(getline(input, line)) {
            if (utility::remove_all(line, " \n\r").empty()) {continue;}
            std::string type = line.substr(0, std::min(6, int(line.size()))); // read the first 6 characters
            auto record_type = Record::find_type(type);

            // programs add their own record types; skip them rather than refusing the whole file, and report them once at the end
            if (!record_type) {unknown_records.insert(type); continue;}

            switch(*record_type) {
                case RecordType::ATOM: {
                    // first just parse it as an atom; we can reuse it anyway even if it is a water molecule
                    PDBAtom atom;
                    atom.parse_pdb(line);
                    normalize_water_name(atom.resName);

                    // check if this is a hydrogen atom
                    if (constants::symbols::is_hydrogen(atom.element)) {
                        hydrogens_found++;
                        deuterium_found += atom.element == constants::atom_t::D && !atom.is_water();
                        if (!settings::general::keep_hydrogens || atom.is_water()) {continue;} // a water is a single site at its oxygen
                    }

                    // check if this is a water molecule
                    if (atom.is_water()) {collection.add(PDBWater(std::move(atom)));} 
                    else {collection.add(std::move(atom));}
                    break;
                } case RecordType::TERMINATE: {
                    Terminate term;
                    term.parse_pdb(line);
                    collection.add(term);
                    break;
                } case RecordType::HEADER: {
                    collection.add(RecordType::HEADER, line);
                    break;
                } case RecordType::FOOTER: {
                    collection.add(RecordType::FOOTER, line);
                    break;
                } case RecordType::NOTYPE: {
                    break;
                } default: {
                    throw except::io_error("PDBReader::read: Malformed input file - unrecognized type \"" + type + "\".");
                }
            };
        }
        input.close();

        if (!unknown_records.empty()) {
            // a file of nothing but unrecognized records is most likely not a PDB file at all
            if (collection.atoms.empty() && collection.waters.empty()) {
                throw except::parse_error("PDBReader::read: No atoms found in \"" + file.str() + "\". Is this a PDB file?");
            }
            std::string names;
            for (const auto& name : unknown_records) {names += " \"" + name + "\"";}
            console::print_warning("PDBReader::read: Skipped lines of unrecognized record types" + names + ".");
        }

        // ensure that the occupancy column is not zeroed out, CHARMM likes to do this
        if (!collection.atoms.empty() && std::ranges::all_of(collection.atoms, [] (const auto& a) {return a.occupancy == 0;})) {
            console::print_warning("PDBReader::read: All atoms have zero occupancy. The occupancy column is assumed unused and is ignored.");
            for (auto& a : collection.atoms) {a.occupancy = 1.0;}
            for (auto& w : collection.waters) {w.occupancy = 1.0;}
        }

        if (!settings::molecule::use_occupancy) {
            for (auto& a : collection.atoms) {a.occupancy = 1.0;}
        }

        if (!settings::general::keep_hydrogens) {
            if (hydrogens_found != 0) {console::print_text("Discarded " + std::to_string(hydrogens_found) + " explicit hydrogen atoms.");}
            if (deuterium_found != 0) {console::print_warning("PDBReader::read: " + std::to_string(deuterium_found) + " of the discarded hydrogens are deuterium, so their labelling is lost. Use 'hydrogens --keep' to keep them as given.");}
        } else {
            if (hydrogens_found == 0) {console::print_warning("PDBReader::read: No explicit hydrogen atoms were found, but 'hydrogens --keep' was specified.");}
        }
    };
}

io::pdb::PDBStructure io::detail::pdb::read(const io::File& path) {
    console::print_info("Reading PDB file from \"" + path.str() + "\"");
    console::increment_indent guard;

    io::pdb::PDBStructure res;
    if (path.append("_part1").exists()) {
        console::print_text("File is split into multiple parts.");
        console::increment_indent guard;
        int i = 1;
        while (path.append("_part" + std::to_string(i)).exists()) {
            console::print_text("Parsed file " + path.append("_part" + std::to_string(i)).str());
            parse_single_file(path.append("_part" + std::to_string(i)), res);
            i++;
        }
    } else {
        parse_single_file(path, res);
    }

    int n_pa = static_cast<int>(res.atoms.size());
    int n_ha = static_cast<int>(res.waters.size());

    console::print_text("Successfully read " + std::to_string(n_pa + n_ha) + " atomic records.");
    if (n_ha != 0) {
        console::increment_indent guard;
        console::print_text(std::to_string(res.waters.size()) + " of these are hydration atoms.");
    }
    return res;
}