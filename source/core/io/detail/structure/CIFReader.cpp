// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#include <io/detail/structure/CIFReader.h>

#include <constants/Constants.h>
#include <io/File.h>
#include <io/pdb/PDBAtom.h>
#include <io/pdb/PDBStructure.h>
#include <io/pdb/PDBWater.h>
#include <residue/detail/Residue.h>
#include <settings/All.h>
#include <utility/Console.h>
#include <utility/StringUtils.h>

#include <algorithm>
#include <fstream>
#include <numeric>
#include <ranges>
#include <unordered_map>

using namespace ausaxs;

using CIFRow = std::vector<std::string>;
struct CIFSection {
    std::vector<std::string> labels;
    std::vector<CIFRow> data;

    bool empty() const {return labels.empty() && data.empty();}

    std::unordered_map<std::string, int> get_label_map() const {
        std::unordered_map<std::string, int> map;
        for (size_t i = 0; i < labels.size(); i++) {
            map[labels[i]] = static_cast<int>(i);
        }
        return map;
    }
};

namespace {
    residue::detail::Residue parse_ion(const CIFSection& atom) {
        if (atom.data.size() != 1) {throw except::io_error("CIFReader::parse_ion: Invalid number of data entries in atom section");}
        auto labels = atom.get_label_map();

        if (!labels.contains("comp_id")) {
            throw except::io_error(R"(CIFReader::parse_ion: Missing required label "comp_id" in "_chem_comp" section)");
        }

        std::string comp_id = atom.data[0][labels.at("comp_id")];
        if (!constants::symbols::detail::string_to_atomt_map.contains(comp_id)) {
            throw except::io_error("CIFReader::parse_ion: Unrecognized ion: \"" + comp_id + "\"");
        }

        // an ion carries no hydrogens; like the form factors, its weight is that of the neutral atom
        residue::detail::Residue residue(comp_id);
        residue.add_atom(comp_id, comp_id, constants::symbols::parse_element_string(comp_id));
        return residue;
    }

    std::vector<residue::detail::Residue> parse_residue(CIFSection& atom, CIFSection& bond) {
        if (atom.data.empty() || bond.data.empty()) {throw except::io_error("CIFReader::parse_residue: Empty data section");}
        auto atom_labels = atom.get_label_map();
        auto bond_labels = bond.get_label_map();

        // mandatory labels
        if (!atom_labels.contains("comp_id") || !atom_labels.contains("atom_id")) {
            throw except::io_error("CIFReader::parse_residue: Missing required labels in \"_chem_comp_atom\" section");
        }

        // optional label
        bool has_alt_atom_id = atom_labels.contains("alt_atom_id");

        // parse atoms
        int i_comp_id = atom_labels.at("comp_id");
        int i_atom_id = atom_labels.at("atom_id");
        int i_alt_atom_id = has_alt_atom_id ? atom_labels.at("alt_atom_id") : i_atom_id;
        int i_type_symbol = atom_labels.at("type_symbol");
        std::vector<residue::detail::Residue> residues;
        std::unordered_map<std::string, size_t> residue_names;
        for (size_t i = 0; i < atom.data.size();) { // nested loops are responsible for incrementing i
            std::string current_comp_id = atom.data[i][i_comp_id];

            residue::detail::Residue residue(current_comp_id);
            if (i+1 == atom.data.size() || atom.data[i+1][i_comp_id] != current_comp_id) {
                // single-atom residue indicates an ion, which carries no hydrogens
                const std::string& atom_id = atom.data[i][i_atom_id];
                residue.add_atom(atom_id, atom_id, constants::symbols::parse_element_string(atom.data[i][i_type_symbol]));
                ++i;
            } else {
                // multi-atom residue
                while (i < atom.data.size() && atom.data[i][i_comp_id] == current_comp_id) {
                    const std::string& atom_id = atom.data[i][i_atom_id];
                    const std::string& type_symbol = atom.data[i][i_type_symbol];
                    const std::string& alt_atom_id = atom.data[i][i_alt_atom_id];
                    residue.add_atom(atom_id, alt_atom_id, constants::symbols::parse_element_string(type_symbol));
                    ++i;
                }
            }

            residues.emplace_back(std::move(residue));
            residue_names[current_comp_id] = residues.size()-1;
        }

        // parse bonds
        if (!bond_labels.contains("comp_id") || !bond_labels.contains("atom_id_1") || !bond_labels.contains("atom_id_2") || !bond_labels.contains("value_order")) {
            throw except::io_error("CIFReader::parse_residue: Missing required labels in \"_chem_comp_bond\" section");
        }

        int i_comp_id_bond = bond_labels.at("comp_id");
        int i_atom_id_1 = bond_labels.at("atom_id_1");
        int i_atom_id_2 = bond_labels.at("atom_id_2");
        int i_value_order = bond_labels.at("value_order");
        for (size_t i = 0; i < bond.data.size();) { // nested loops are responsible for incrementing i
            const std::string& current_comp_id = bond.data[i][i_comp_id_bond];

            // parse bonds
            auto& current_residue = residues[residue_names.at(current_comp_id)];
            while (i < bond.data.size() && bond.data[i][i_comp_id_bond] == current_comp_id) {
                const std::string& atom_id_1 = bond.data[i][i_atom_id_1];
                const std::string& atom_id_2 = bond.data[i][i_atom_id_2];
                int value_order = residue::detail::Bond::parse_order(bond.data[i][i_value_order]);
                current_residue.apply_bond(residue::detail::Bond(atom_id_1, atom_id_2, value_order));
                ++i;
            }

            // remove a hydrogen bond from the N-terminus since it will almost always be bonded to the CA of the next chain
            if (const auto& m = current_residue.get_name_map(); m.contains("N")) {
                current_residue.get_atoms()[(m.at("N"))].hydrogen_bonds -= 1;
            }
        }

        return residues;
    }

    void parse_chem_comp_section(CIFSection& atom, CIFSection& bond) {
        auto residues = parse_residue(atom, bond);
        for (auto& residue : residues) {
            constants::hydrogen_atoms::residues.insert_ccd(residue.get_name(), residue.to_map());
        }
    }

    void parse_atom_site_section(CIFSection& atom, io::pdb::PDBStructure& collection, bool allow_fractional_coords = false) {
        if (atom.data.empty()) {throw except::io_error("CIFReader::parse_atom_site_section: Empty data section");}
        auto labels = atom.get_label_map();

        // PDB & mmCIF equivalence:
        //   Section   	        _atom_site.group_PDB   	 
        //   Serial_No   	    _atom_site.id   	 
        //   Atom_Name   	    _atom_site.auth_atom_id   	 
        //   Alt_Loc   	        _atom_site.label_alt_id   	 
        //   Residue_Name       _atom_site.auth_comp_id   	 
        //   Strand_ID   	    _atom_site.auth_asym_id   	 
        //   Residue_No   	    _atom_site.auth_seq_id   	 
        //   Ins_Code   	    _atom_site.pdbx_PDB_ins_code   	 
        //   X   	            _atom_site.Cartn_x   	 
        //   Y   	            _atom_site.Cartn_y   	 
        //   Z   	            _atom_site.Cartn_z   	 
        //   Occupancy   	    _atom_site.occupancy   	 
        //   T_Factor   	    _atom_site.B_iso_or_equiv   	 
        //   Sigma_X   	        _atom_site.Cartn_x_esd   	 
        //   Sigma_Y   	        _atom_site.Cartn_y_esd   	 
        //   Sigma_Z   	        _atom_site.Cartn_z_esd   	 
        //   Sigma_Occupancy    _atom_site.occupancy_esd   	 
        //   Sigma_T_Factor     _atom_site.B_iso_or_equiv_esd   	 
        //   Symbol           	_atom_site.type_symbol   	 
        //   Charge           	_atom_site.pdbx_formal_charge   	 

        std::string s_residue_name = "auth_comp_id";
        std::string s_coords_x = "Cartn_x";
        std::string s_coords_y = "Cartn_y";
        std::string s_coords_z = "Cartn_z";
        std::string default_to_ATOM;
        std::string default_to_UNK; // residue
        bool has_residue_name = labels.contains(s_residue_name);
        {   // mandatory data 

            // prefer author labels
            if (!has_residue_name) {s_residue_name = "label_comp_id"; has_residue_name = labels.contains(s_residue_name);}

            if (!labels.contains("group_PDB")) {        // HETATM or ATOM
                console::print_text("Warning: CIF file missing required label \"group_PDB\". Assuming all atoms are standard ATOM records.");
                default_to_ATOM = "ATOM";
            } if (!has_residue_name) {                  // residue name
                collection.supports_implicit_hydrogens = false;
                default_to_UNK = "UNK";
            } if (!labels.contains(s_coords_x)) {        // x-coordinate
                if (allow_fractional_coords) {
                    s_coords_x = "fract_x";
                    if (!labels.contains(s_coords_x)) {
                        throw except::io_error("CIFReader::parse_atom_site_section: Missing required label \"Cartn_x\"");
                    }
                }
            } if (!labels.contains(s_coords_y)) {        // y-coordinate
                if (allow_fractional_coords) {
                    s_coords_y = "fract_y";
                    if (!labels.contains(s_coords_y)) {
                        throw except::io_error("CIFReader::parse_atom_site_section: Missing required label \"Cartn_y\"");
                    }
                }
            } if (!labels.contains(s_coords_z)) {        // z-coordinate
                if (allow_fractional_coords) {
                    s_coords_z = "fract_z";
                    if (!labels.contains(s_coords_z)) {
                        throw except::io_error("CIFReader::parse_atom_site_section: Missing required label \"Cartn_z\"");
                    }
                }
            } if (!labels.contains("type_symbol")) {    // atomic element
                throw except::io_error("CIFReader::parse_atom_site_section: Missing required label \"type_symbol\"");
            }
        }

        bool optional_data = true;
        std::string s_atom_name = "auth_atom_id";
        std::string s_chainID = "auth_asym_id";
        std::string s_residue_sequence_number = "auth_seq_id";
        bool has_atom_name = labels.contains(s_atom_name);
        bool has_chainID = labels.contains(s_chainID);
        bool has_resSeq = labels.contains(s_residue_sequence_number);
        {   // prefer author labels
            if (!has_atom_name) {s_atom_name = "label_atom_id"; has_atom_name = labels.contains(s_atom_name);}
            if (!has_chainID) {s_chainID = "label_asym_id"; has_chainID = labels.contains(s_chainID);}
            if (!has_resSeq) {s_residue_sequence_number = "label_seq_id"; has_resSeq = labels.contains(s_residue_sequence_number);}
        }

        int i_group_PDB = default_to_ATOM.empty() ? labels.at("group_PDB") : -1;
        int i_label_comp_id = default_to_UNK.empty() ? labels.at(s_residue_name) : -1;
        int i_coord_x = labels.at(s_coords_x);
        int i_coord_y = labels.at(s_coords_y);
        int i_coord_z = labels.at(s_coords_z);
        int i_type_symbol = labels.at("type_symbol");

        // resolve each optional field independently
        bool has_serial = labels.contains("id");
        bool has_alt_loc = labels.contains("label_alt_id");
        bool has_ins_code = labels.contains("pdbx_PDB_ins_code");
        bool has_occupancy = labels.contains("occupancy");
        bool has_temp_factor = labels.contains("B_iso_or_equiv");
        bool has_charge = labels.contains("pdbx_formal_charge");
        optional_data = has_serial && has_alt_loc && has_atom_name && has_chainID && has_resSeq && has_ins_code && has_occupancy && has_temp_factor && has_charge;
        if (!optional_data) {
            console::print_text("CIFReader::parse_atom_site_section: Missing optional labels in \"_atom_site\" section. Loading whatever is available.");
        }
        if (!has_atom_name) {collection.supports_implicit_hydrogens = false;}

        int i_id = 0, i_label_atom_id = 0, i_label_alt_id = 0, i_label_asym_id = 0, i_label_seq_id = 0,
            i_PDB_ins_code = 0, i_occupancy = 0, i_B_iso_or_equiv = 0, i_pdbx_formal_charge = 0
        ;
        if (has_atom_name)   {i_label_atom_id    = labels.at(s_atom_name);}
        if (has_serial)      {i_id               = labels.at("id");}
        if (has_alt_loc)     {i_label_alt_id     = labels.at("label_alt_id");}
        if (has_chainID)     {i_label_asym_id    = labels.at(s_chainID);}
        if (has_resSeq)      {i_label_seq_id     = labels.at(s_residue_sequence_number);}
        if (has_ins_code)    {i_PDB_ins_code     = labels.at("pdbx_PDB_ins_code");}
        if (has_occupancy)   {i_occupancy        = labels.at("occupancy");}
        if (has_temp_factor) {i_B_iso_or_equiv   = labels.at("B_iso_or_equiv");}
        if (has_charge)      {i_pdbx_formal_charge = labels.at("pdbx_formal_charge");}

        // mmCIF chain names are strings, but a PDB record holds a single character, so each distinct name is given its own character.
        // A one-character name keeps itself if free; longer names take free identifiers from the back of the table, away from the usual letters.
        std::unordered_map<std::string, char> chain_names;
        std::string used_chain_ids;
        auto chain_id = [&] (const std::string& name) {
            if (auto it = chain_names.find(name); it != chain_names.end()) {return it->second;}
            char id = name[0];
            if (name.size() != 1 || used_chain_ids.contains(id)) {
                auto table = io::pdb::chain_identifiers | std::views::reverse;
                auto free = std::ranges::find_if(table, [&] (char c) {return !used_chain_ids.contains(c);});
                if (free == table.end()) {
                    return chain_names[name] = io::pdb::chain_identifiers[chain_names.size() % io::pdb::chain_identifiers.size()];
                }
                id = *free;
            }
            used_chain_ids += id;
            return chain_names[name] = id;
        };

        int hydrogens_found = 0;
        int deuterium_found = 0;
        for (auto& data : atom.data) {
            auto& group_PDB = default_to_ATOM.empty() ? data[i_group_PDB] : default_to_ATOM;
            if (io::pdb::Record::get_type(group_PDB) != io::pdb::RecordType::ATOM) {
                throw except::io_error("CIFReader::parse_atom_site_section: Unrecognized group_PDB \"" + group_PDB + "\"");
            }

            int serial = 0, resSeq = 0;
            double occupancy = 1, tempFactor = 0;
            char chainID = ' ';
            std::string name, altLoc, resName, iCode, charge;
            Vector3<double> coords;
            constants::atom_t element;

            // load mandatory data
            try {
                name = has_atom_name ? data[i_label_atom_id] : data[i_type_symbol];
                resName = default_to_UNK.empty() ? data[i_label_comp_id] : default_to_UNK;
                coords = {
                    std::stod(data[i_coord_x]), 
                    std::stod(data[i_coord_y]), 
                    std::stod(data[i_coord_z]),
                };
                element = constants::symbols::parse_element_string(data[i_type_symbol]);
                if (has_alt_loc)     {altLoc   = data[i_label_alt_id];}
                if (has_chainID)     {chainID  = chain_id(data[i_label_asym_id]);}
                if (has_ins_code)    {iCode    = data[i_PDB_ins_code];}
                if (has_charge)      {charge   = data[i_pdbx_formal_charge];}
                if (has_serial      && !data[i_id].starts_with('.'))            {serial     = std::stoi(data[i_id]);}
                if (has_resSeq      && !data[i_label_seq_id].starts_with('.'))  {resSeq     = std::stoi(data[i_label_seq_id]);}
                if (has_occupancy   && !data[i_occupancy].starts_with('.'))     {occupancy  = std::stod(data[i_occupancy]);}
                if (has_temp_factor && !data[i_B_iso_or_equiv].starts_with('.')) {tempFactor = std::stod(data[i_B_iso_or_equiv]);}
            } catch (const std::exception&) {
                console::print_warning("CIFReader::parse_atom_site_section: Invalid field values in line:");
                console::print_warning(
                    "\"" + 
                    std::accumulate(
                        data.begin(), data.end(), std::string(), 
                        [] (const std::string& a, const std::string& b) {return a + " " + b;}
                    ) + "\".");
                throw;
            }
            io::pdb::normalize_water_name(resName);
            io::pdb::PDBAtom a(serial, name, altLoc, resName, chainID, resSeq, iCode, coords, occupancy, tempFactor, element, charge);

            // check if this is a hydrogen atom
            if (constants::symbols::is_hydrogen(a.element)) {
                hydrogens_found++;
                deuterium_found += static_cast<int>(a.element == constants::atom_t::D && !a.is_water());
                if (!settings::general::keep_hydrogens || a.is_water()) {continue;} // a water is a single site at its oxygen
            }

            // check if this is a water molecule
            if (a.is_water()) {collection.add(io::pdb::PDBWater(std::move(a)));} 
            else {collection.add(std::move(a));}
        }

        if (used_chain_ids.size() < chain_names.size()) {
            console::print_warning(
                "CIFReader::read: The structure has " + std::to_string(chain_names.size()) + " chains, more than can be given distinct single-character "
                "identifiers. Some chains share an identifier and may be treated as one."
            );
        }

        // ensure that the occupancy column is not zeroed out, CHARMM likes to do this
        if (!collection.atoms.empty() && std::ranges::all_of(collection.atoms, [] (const auto& a) {return a.occupancy == 0;})) {
            console::print_warning("CIFReader::read: All atoms have zero occupancy. The occupancy column is assumed unused and is ignored.");
            for (auto& a : collection.atoms) {a.occupancy = 1.0;}
            for (auto& w : collection.waters) {w.occupancy = 1.0;}
        }

        if (!settings::molecule::use_occupancy) {
            for (auto& a : collection.atoms) {a.occupancy = 1.0;}
        }

        if (!settings::general::keep_hydrogens) {
            if (hydrogens_found != 0) {console::print_text("Discarded " + std::to_string(hydrogens_found) + " explicit hydrogen atoms.");}
            if (deuterium_found != 0) {console::print_warning("CIFReader::read: " + std::to_string(deuterium_found) + " of the discarded hydrogens are deuterium, so their labelling is lost. Use 'hydrogens --keep' to keep them as given.");}
        } else {
            if (hydrogens_found == 0) {console::print_warning("CIFReader::read: No explicit hydrogen atoms were found, but 'hydrogens --keep' was specified.");}
        }
    }

    /**
    * @brief Extract all consecutive labels matching a given pattern, including associated data.
    *        The input stream will be advanced to the end of the block. 
    * 
    * @param pattern The label pattern to match.
    * @param first_match The first line that matched the pattern. This is necessary since the line has already been read.
    * @param input The input stream to read from.
    */
    CIFSection extract_section(std::string_view pattern, std::string_view first_match, std::ifstream& input) {
        std::vector<std::string> labels;
        std::vector<std::vector<std::string>> data;

        // read labels
        std::string line = std::string(first_match);
        std::streampos line_position = input.tellg();
        data.emplace_back(); // add an empty data entry in case the labels also contains data
        do {
            line = utility::remove_leading(utility::remove_trailing(line, "\n\r"), " ");
            if (!line.empty() && line.starts_with('_')) { // label line
                auto tokens = utility::split(line, ' ');

                // remove the pattern (and the following . or _) from the label
                if (!tokens[0].starts_with(pattern)) {
                    // end of section, and no data will follow
                    if (data[0].empty()) {throw except::io_error(
                        "CIFReader::read: Label group matching \"" + std::string(pattern) + "\""
                        " do not have inline data and is followed by more labels. This appears to be a bug. "
                    );}
                    input.seekg(line_position);
                    return CIFSection{.labels=std::move(labels), .data=std::move(data)};
                }
                labels.emplace_back(tokens[0].substr(pattern.size()+1));

                // if the label is followed by a value, add it to the data
                if (tokens.size() == 2) {data[0].emplace_back(std::move(tokens[1]));}
            } else if (!line.empty()) {
                break;
            }
            line_position = input.tellg();
        } while (getline(input, line));
        if (data[0].empty()) {data.pop_back();} // remove the dummy data if empty

        static auto starts_with_quotation = [] (std::string_view s) -> bool {
            return s.starts_with('"') || s.starts_with('\'');
        };
        static auto ends_with_quotation = [] (std::string_view s) -> bool {
            return s.ends_with('"') || s.ends_with('\'');
        };

        // read data. note that the first iteration is working on the last read line from the previous loop
        do {
            line = utility::remove_leading_and_trailing(utility::remove_trailing(line, "\n\r"), " ");
            if (line.starts_with('#') || line.starts_with('_')) {break;} // end of loop section
            if (line.empty()) {continue;}
            auto values = utility::split(line, " ");

            int concatenated = 0;
            for (size_t i = 0; i < values.size(); i++) {
                if (starts_with_quotation(values[i])) {
                    if (ends_with_quotation(values[i])) {
                        // single-word quoted value
                        values[i] = values[i].substr(1, values[i].size()-2);
                    } else {
                        // search for the terminating quote
                        bool found_termination = false;
                        for (size_t j = i+1; j < values.size(); j++) {
                            if (ends_with_quotation(values[j])) {
                                // build concatenated value from values[i]..values[j], stripping quotes
                                std::string concatenated_value = std::string(values[i].substr(1)); // remove starting quote
                                for (size_t k = i+1; k < j; k++) {
                                    concatenated_value += " " + values[k];
                                }
                                concatenated_value += " " + std::string(values[j].substr(0, values[j].size()-1)); // remove ending quote

                                // compute how many slots we will remove (number of tokens merged)
                                size_t shift = j - i;
                                values[i - concatenated] = std::move(concatenated_value);
                                concatenated += static_cast<int>(shift);
                                i = j; // skip to the end of the quoted value (outer loop will advance i++ to j+1)
                                found_termination = true;
                                break;
                            }
                        }
                        if (found_termination) {continue;}
                        throw except::io_error("CIFReader::read: Unterminated quote in data section: \n\"" + line + "\"");
                    }
                }
                values[i-concatenated] = values[i];
            }
            values.resize(values.size()-concatenated);

            // sanity check
            if (values.size() != labels.size()) {
                throw except::io_error(
                    "CIFReader::read: Inconsistent number of values in data section: \n\"" + line + "\"" +
                    "\nExpected " + std::to_string(labels.size()) + " values, got " + std::to_string(values.size())
                );
            }

            line_position = input.tellg();
            data.emplace_back(std::move(values));
        } while (getline(input, line) && !line.starts_with("loop_"));

        if (line.starts_with("loop_")) {input.seekg(line_position);}

        return {.labels=std::move(labels), .data=std::move(data)};
    }
}

std::vector<residue::detail::Residue> io::detail::cif::read_residue(const io::File& path) {
    std::ifstream input(path);
    if (!input.is_open()) {throw except::io_error("CIFReader::read_residue: Could not open file \"" + path.str() + "\"");}

    std::string line;
    CIFSection chem_comp_atom, chem_comp_bond;
    while(getline(input, line)) {
        // match the label prefix only; categories such as "_pdbx_chem_comp_atom_coordination" contain the pattern further in
        line = utility::remove_leading(utility::remove_all(line, "\n\r"), " ");
        if (line.starts_with("_chem_comp_atom")) {
            chem_comp_atom = extract_section("_chem_comp_atom", line, input);
        }

        if (line.starts_with("_chem_comp_bond")) {
            chem_comp_bond = extract_section("_chem_comp_bond", line, input);
        }
    }

    if (chem_comp_bond.empty()) {
        if (chem_comp_atom.empty()) {throw except::io_error("CIFReader::read_residue: Could not find any data sections in file \"" + path.str() + "\"");}
        return {parse_ion(chem_comp_atom)};
    }         return parse_residue(chem_comp_atom, chem_comp_bond);
   
}

namespace {
    io::pdb::PDBStructure read_pdbx(CIFSection&& chem_comp_atom, CIFSection&& chem_comp_bond, CIFSection&& atom_site, const std::string& path) { // NOLINT
        if (atom_site.empty()) {throw except::io_error("CIFReader::read: Could not find any atomic data section in file \"" + path + "\"");}
        if (!chem_comp_atom.empty() && !chem_comp_bond.empty()) {parse_chem_comp_section(chem_comp_atom, chem_comp_bond);}

        io::pdb::PDBStructure file;
        parse_atom_site_section(atom_site, file);

        int n_pa = static_cast<int>(file.atoms.size());
        int n_ha = static_cast<int>(file.waters.size());

        console::print_text("Successfully read " + std::to_string(n_pa + n_ha) + " atomic records.");
        if (n_ha != 0) {
            console::increment_indent guard;
            console::print_text(std::to_string(file.waters.size()) + " of these are hydration atoms.");
        }
        return file;
    }

    io::pdb::PDBStructure read_crystal(CIFSection&& cell_, CIFSection&& atom_site, const std::string& /*unused*/) { // NOLINT
        io::pdb::PDBStructure file;

        double a, b, c;
        double alpha = 90, beta = 90, gamma = 90;
        {
            auto labels = cell_.get_label_map();
            if (!labels.contains("length_a") || !labels.contains("length_b") || !labels.contains("length_c")){
                throw except::io_error("CIFReader::read_crystal: Missing required cell size labels in \"_cell\" section");
            }
            if (!labels.contains("angle_alpha") || !labels.contains("angle_beta") || !labels.contains("angle_gamma")) {
                console::print_text("CIFReader::read_crystal: Missing optional cell angle labels in \"_cell\" section. Assuming 90 degree angles.");
            } else {
                alpha = std::stod(cell_.data[0][labels.at("angle_alpha")]);
                beta  = std::stod(cell_.data[0][labels.at("angle_beta")]);
                gamma = std::stod(cell_.data[0][labels.at("angle_gamma")]);
            }
            a = std::stod(cell_.data[0][labels.at("length_a")]);
            b = std::stod(cell_.data[0][labels.at("length_b")]);
            c = std::stod(cell_.data[0][labels.at("length_c")]);
        }

        if (alpha != 90 || beta != 90 || gamma != 90) {
            console::print_warning("CIFReader::read_crystal: Non-orthogonal unit cells are currently not supported.");
        }
        parse_atom_site_section(atom_site, file, true);
        for (auto& atom : file.atoms) {
            atom.coords.x() *= a;
            atom.coords.y() *= b;
            atom.coords.z() *= c;
        }

        return file;
    }
}

io::pdb::PDBStructure io::detail::cif::read(const io::File& path) {
    console::print_info("Reading CIF file from \"" + path.str() + "\"");
    console::increment_indent guard;

    std::ifstream input(path);
    if (!input.is_open()) {throw except::io_error("CIFReader::read: Could not open file \"" + path.str() + "\"");}

    std::string line;
    CIFSection chem_comp_atom, chem_comp_bond, atom_site, cell_;
    while(getline(input, line)) {
        line = utility::remove_leading(utility::remove_all(line, "\n\r"), " ");
        if (line.starts_with("_chem_comp_atom")) {
            chem_comp_atom = extract_section("_chem_comp_atom", line, input);
        }

        if (line.starts_with("_chem_comp_bond")) {
            chem_comp_bond = extract_section("_chem_comp_bond", line, input);
        }

        if (line.starts_with("_atom_site")) {
            // we have to be a little careful since there may be multiple sections matching "_atom_site*"
            // the main one will probably contain "type_symbol", however, so we use that to identify it
            auto sec = extract_section("_atom_site", line, input);
            if (sec.get_label_map().contains("type_symbol")) {
                atom_site = std::move(sec);
            }
        }

        if (line.starts_with("_cell")) {
            cell_ = extract_section("_cell", line, input);
        }
    }
    if (!cell_.empty() && chem_comp_atom.empty() && chem_comp_bond.empty()) {
        // this is likely a crystal structure file
        return read_crystal(std::move(cell_), std::move(atom_site), path.str());
    }
    return read_pdbx(std::move(chem_comp_atom), std::move(chem_comp_bond), std::move(atom_site), path.str());
}