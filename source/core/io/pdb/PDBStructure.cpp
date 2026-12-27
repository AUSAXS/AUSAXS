// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#include <io/pdb/PDBStructure.h>

#include <constants/Constants.h>
#include <data/Body.h>
#include <data/Molecule.h>
#include <io/pdb/PDBAtom.h>
#include <io/pdb/PDBWater.h>
#include <settings/GeneralSettings.h>
#include <settings/MoleculeSettings.h>
#include <settings/ScatteringSettings.h>
#include <utility/Console.h>

#include <algorithm>
#include <cassert>
#include <cmath>
#include <string>
#include <string_view>
#include <utility>

using namespace ausaxs;
using namespace ausaxs::io::pdb;

PDBStructure::PDBStructure() = default;

PDBStructure::~PDBStructure() = default;

PDBStructure::PDBStructure(const std::vector<PDBAtom>& atoms, const std::vector<PDBWater>& waters) : waters(waters) {
    this->atoms.reserve(atoms.size());
    for (const auto& a : atoms) {add(a);} // the copy also records whether there are hydrogens
}

PDBStructure::PDBStructure(const std::vector<PDBAtom>& atoms, const std::vector<PDBWater>& waters, Header header, Footer footer, Terminate terminate)
    : PDBStructure(atoms, waters)
{
    this->header = std::move(header);
    this->footer = std::move(footer);
    this->terminate = std::move(terminate);
}

// A PDB chain identifier is a single character, so the writer cannot simply count upwards. The available identifiers are cycled instead, which keeps the
// output well-formed for structures with more chains than there are letters. Such a structure cannot be written without ambiguity anyway.
static constexpr std::string_view chain_identifiers = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789";

namespace {
    char chain_identifier(int index) {
        return chain_identifiers[index % chain_identifiers.size()];
    }

    // Inverse of chain_identifier. Identifiers outside the table - such as the blank chain of a file carrying no chain information - map to the first slot.
    int chain_index(char identifier) {
        auto i = chain_identifiers.find(identifier);
        return i == std::string_view::npos ? 0 : static_cast<int>(i);
    }

    auto add_single_body = [] (std::vector<PDBAtom>& atoms, std::vector<PDBWater>& waters, bool& has_hydrogens, const data::Body& body, int& serial, int& residue_serial, int& chain) {
        auto b = body.symmetry().explicit_structure();
        auto asize = body.size_atom();
        auto batoms = b.atoms;

        const auto& metadata = body.get_metadata();
        observer_ptr<const std::vector<data::backbone_t>> backbone = (metadata && metadata->backbone)    ? &metadata->backbone.value()    : nullptr;
        observer_ptr<const std::vector<int>>              resseq   = (metadata && metadata->residue_seq) ? &metadata->residue_seq.value() : nullptr;
        observer_ptr<const std::vector<char>>             chain_id = (metadata && metadata->chain_id)    ? &metadata->chain_id.value()    : nullptr;
        observer_ptr<const std::vector<float>>            occ      = (metadata && metadata->occupancy)   ? &metadata->occupancy.value()   : nullptr;
        observer_ptr<const std::vector<std::string>>      aname    = (metadata && metadata->atom_name)   ? &metadata->atom_name.value()   : nullptr;
        observer_ptr<const std::vector<std::string>>      rname    = (metadata && metadata->residue_name)? &metadata->residue_name.value(): nullptr;
        observer_ptr<const std::vector<constants::atom_t>> elem    = (metadata && metadata->element)     ? &metadata->element.value()     : nullptr;

        for (int i = 0; i < static_cast<int>(batoms.size()); ++i) {
            // the body may contain symmetry duplicates, so we need to index the metadata modulo the number of atoms in the original body
            const auto& a = batoms[i];
            int midx = i % asize;

            if (midx == 0) {++chain;}
            else if (chain_id && (*chain_id)[midx] != (*chain_id)[midx-1]) {++chain;}

            std::string name;
            if (aname && !(*aname)[midx].empty()) {
                name = (*aname)[midx];
            } else {
                name = form_factor::to_string(a.form_factor_type());
                if (backbone) {
                    switch ((*backbone)[midx]) {
                        case data::backbone_t::n:       name = "N";  break;
                        case data::backbone_t::c_alpha: name = "CA"; break;
                        case data::backbone_t::c:       name = "C";  break;
                        case data::backbone_t::o:       name = "O";  break;
                        case data::backbone_t::none:    break;
                    }
                }
            }

            int resSeq = resseq ? (*resseq)[midx] : 0;
            std::string resName = (rname && !(*rname)[midx].empty()) ? (*rname)[midx].substr(0, 3) : "UNK"; // truncate to 3 chars
            double occupancy = occ ? (*occ)[midx] : 1;

            // elements without a form factor type of their own (Po, M, dummy, ...) share OTHER, which maps back to argon, so the source element must be preferred
            constants::atom_t element = (elem && (*elem)[midx] != constants::atom_t::unknown) ? (*elem)[midx] : form_factor::to_atom_type(a.form_factor_type());
            has_hydrogens |= constants::symbols::is_hydrogen(element);

            atoms.emplace_back(
                ++serial, name, "", resName, chain_identifier(chain), resSeq, "", a.coordinates(), occupancy, 1, element, ""
            );
        }

        if (b.waters.empty()) {return;}
        for (const auto& w : b.waters) {
            waters.emplace_back(
                ++serial, "O", "", "HOH", chain_identifier(chain), ++residue_serial, "", w.coordinates(), 1, 1, constants::atom_t::O, ""
            );
        }
    };
}

PDBStructure::PDBStructure(const data::Body& body) {
    int serial = 0;
    int residue_serial = 0;
    int chain = -1; // add_single_body advances to the first identifier before using it
    atoms.reserve(body.size_atom()*(body.size_symmetry()+1));
    waters.reserve(body.symmetry().size_water_total());
    add_single_body(this->atoms, this->waters, this->has_explicit_hydrogens, body, serial, residue_serial, chain);
    refresh();
}

PDBStructure::PDBStructure(const data::Molecule& molecule) {
    int serial = 0;
    int residue_serial = 0;
    int chain = -1; // add_single_body advances to the first identifier before using it
    atoms.reserve(molecule.size_atom());
    waters.reserve(molecule.size_water());
    for (const auto& body : molecule.get_bodies()) {
        add_single_body(this->atoms, this->waters, this->has_explicit_hydrogens, body, serial, residue_serial, chain);
    }
    refresh();
}

void PDBStructure::update(std::vector<PDBAtom>& patoms, std::vector<PDBWater>& hatoms) {
    atoms.clear();
    atoms.reserve(patoms.size());
    has_explicit_hydrogens = false;
    for (const auto& a : patoms) {add(a);} // the copy also records whether there are hydrogens
    waters = hatoms;
}

namespace {
    /**
     * @brief Append an atom, keeping a single conformer of its residue: the more occupied one, the one already present on ties.
     *
     * The conformers of a residue are listed together, so only the atoms of its residue at the end of the vector need to be searched. These hold at most
     * one altLoc, since every addition enforces it. The occupancy of a conformer is the same for all its atoms, so the first atom of a new conformer
     * decides between the two.
     */
    template<typename T>
    void add_one_conformer(std::vector<T>& atoms, T&& a) {
        if (!a.altLoc.empty()) {
            auto residue = std::find_if_not(atoms.rbegin(), atoms.rend(), [&a] (const T& b) {
                return b.chainID == a.chainID && b.resSeq == a.resSeq && b.iCode == a.iCode;
            }).base();
            auto kept = std::find_if(residue, atoms.end(), [&a] (const T& b) {return !b.altLoc.empty() && b.altLoc != a.altLoc;});
            if (kept != atoms.end()) {
                if (a.occupancy <= kept->occupancy) {return;}
                std::string discarded = kept->altLoc;
                atoms.erase(std::remove_if(kept, atoms.end(), [&discarded] (const T& b) {return b.altLoc == discarded;}), atoms.end());
            }
        }
        atoms.push_back(std::forward<T>(a));
    }
}

void PDBStructure::add(const PDBAtom& a) {
    has_explicit_hydrogens |= constants::symbols::is_hydrogen(a.element);
    add_one_conformer(atoms, PDBAtom(a));
}

void PDBStructure::add(PDBAtom&& a) {
    has_explicit_hydrogens |= constants::symbols::is_hydrogen(a.element);
    add_one_conformer(atoms, std::move(a));
}

void PDBStructure::add(const PDBWater& w) {
    add_one_conformer(waters, PDBWater(w));
}

void PDBStructure::add(PDBWater&& w) {
    add_one_conformer(waters, std::move(w));
}

void PDBStructure::add(const Terminate& ter) {
    terminate = ter;
}

void PDBStructure::add(const RecordType& type, const std::string& s) {
    assert((type == RecordType::HEADER || type == RecordType::FOOTER) && R"(PDBStructure::add: Type is not "HEADER" or "FOOTER"!)");
    if (type == RecordType::HEADER) {
        header.add(s);
    } else if (type == RecordType::FOOTER) {
        footer.add(s);
    }
}

void PDBStructure::refresh() {
    if (atoms.empty()) {
        terminate = Terminate(-1, "", ' ', -1, ""); 
        return;
    }

    bool terminate_inserted = false;
    int resSeq = 0; int serial = atoms[0].serial;

    auto insert_ter = [&] () {
        // last atom before the terminate
        // we need this to determine what chainID and resSeq to use for the terminate and hetatms
        const PDBAtom& a = atoms.at(serial-1-atoms[0].serial);
        resSeq = a.resSeq;
        if (serial != 0) {terminate = Terminate(serial, a.resName, a.chainID, a.resSeq, " ");}
        terminate_inserted = true;
    };

    for (auto& a : atoms) {
        if (!terminate_inserted && a.get_type() == RecordType::WATER) {
            insert_ter();
            resSeq++; // TER records always denotes the end of a sequence
            serial++;
        }
        a.serial = serial++ % 100000; // fix possible errors in the serial
    }

    if (!terminate_inserted) {
        insert_ter();
        resSeq++; // TER records always denotes the end of a sequence
        serial++;
    }

    int chain = chain_index(atoms[atoms.size()-1].chainID) + 1;
    resSeq = atoms[atoms.size()-1].resSeq + 1;
    for (auto& a : waters) {
        a.serial = serial++ % 100000;
        a.resSeq = resSeq++ % 10000;
        a.chainID = chain_identifier(chain + resSeq/10000);
    }
}

namespace {
    /**
     * @brief The implicit hydrogens of a single atom.
     */
    struct ImplicitHydrogens {
        constants::atomic_group_t group = constants::atomic_group_t::unknown;
        double count = 0; // hydrogens which are not already part of the form factor of the group; may be a residue average for unknown atom names
    };

    /**
     * @brief Correct the hydrogens of the sites whose protonation depends on the structure rather than on the residue definition:
     *        chain N-termini are NH3+ at pH 7, disulfide-bonded cysteines have no thiol hydrogen,
     *        and nucleotide O3'/O5' are hydroxyls only at the chain ends, where no phosphate is bonded.
     */
    void update_geometry_dependent_form_factors(const PDBStructure& structure, std::vector<ImplicitHydrogens>& hydrogens) {
        constexpr auto N = constants::atom_t::N, O = constants::atom_t::O, P = constants::atom_t::P, S = constants::atom_t::S;
        const auto& atoms = structure.atoms;
        const int size = static_cast<int>(atoms.size());
        auto known = [] (const PDBAtom& a) {return constants::hydrogen_atoms::residues.load(a.resName);};

        static auto set_hydrogens = [&] (ImplicitHydrogens& h, constants::atom_t element, int hydrogens) {
            h.group = constants::symbols::get_atomic_group(element, hydrogens);
            h.count = form_factor::has_implicit_hydrogens(form_factor::get_type(element, h.group)) ? 0 : hydrogens;
        };

        static auto same_residue = [] (const PDBAtom& a, const PDBAtom& b) {
            return a.chainID == b.chainID && a.resSeq == b.resSeq && a.iCode == b.iCode && a.resName == b.resName;
        };

        // N-termini: the backbone N of the first residue of each chain
        auto is_backbone_n = [&] (int i) {return atoms[i].element == N && atoms[i].name == "N" && known(atoms[i]);};
        auto protonate_n_terminus = [&] (int first) {
            for (int i = first; i < size && same_residue(atoms[first], atoms[i]); ++i) {
                if (!is_backbone_n(i)) {continue;}
                const auto& n = atoms[i];
                int chain_hydrogens = static_cast<int>(std::round(constants::hydrogen_atoms::residues.get_hydrogens(n.resName, n.name, N)));
                set_hydrogens(hydrogens[i], N, chain_hydrogens + 2);
                return;
            }
        };
        // disulfides: two cysteine SG of different residues within bonding distance
        auto is_sg = [&] (int i) {return atoms[i].element == S && atoms[i].name == "SG" && known(atoms[i]);};
        std::vector<int> sg;

        // nucleic-acid sugars: the O3' and O5' hydroxyls, and the phosphorus atoms that may esterify them
        auto is_sugar_oh = [&] (int i) {
            const auto& name = atoms[i].name;
            return atoms[i].element == O && (name == "O3'" || name == "O5'" || name == "O3*" || name == "O5*") && known(atoms[i]);
        };
        std::vector<int> sugar_oh, phosphorus;

        // single pass: protonate each chain's N-terminus and collect the cysteine SG, sugar hydroxyls and phosphorus
        // a chain also starts where the backbone numbering restarts under the same ID (copies without their own ID, e.g. MD output);
        // only backbone N are compared, since ligands are often numbered out of sequence
        int prev_n = -1;
        for (int i = 0; i < size; ++i) {
            if (i == 0 || atoms[i-1].chainID != atoms[i].chainID) {protonate_n_terminus(i);}
            if (is_backbone_n(i)) {
                if (prev_n != -1 && atoms[prev_n].chainID == atoms[i].chainID && atoms[i].resSeq < atoms[prev_n].resSeq) {protonate_n_terminus(i);}
                prev_n = i;
            }

            // the categories are of different elements (S, O, P), so an atom belongs to at most one
            if (is_sg(i)) {sg.emplace_back(i);}
            else if (is_sugar_oh(i)) {sugar_oh.emplace_back(i);}
            else if (atoms[i].element == P) {phosphorus.emplace_back(i);}
        }

        constexpr double disulfide_cutoff = 2.5; // bonded S-S is ~2.05 Å, non-bonded SG contacts >~3.5 Å
        for (int i = 0; i < static_cast<int>(sg.size()); ++i) {
            for (int j = i+1; j < static_cast<int>(sg.size()); ++j) {
                const auto& a = atoms[sg[i]];
                const auto& b = atoms[sg[j]];
                if (same_residue(a, b) || disulfide_cutoff <= a.coords.distance(b.coords)) {continue;}
                set_hydrogens(hydrogens[sg[i]], S, 0);
                set_hydrogens(hydrogens[sg[j]], S, 0);
            }
        }

        // a sugar O3' or O5' keeps its hydrogen only where no phosphate is bonded to it: the chain termini
        constexpr double phosphoester_cutoff = 2.0; // bonded P-O is ~1.6 Å
        for (int i : sugar_oh) {
            bool esterified = std::ranges::any_of(phosphorus, [&] (int p) {return atoms[i].coords.distance(atoms[p].coords) < phosphoester_cutoff;});
            set_hydrogens(hydrogens[i], O, esterified ? 0 : 1);
        }
    }

    /**
     * @brief Determine the implicit hydrogens of every atom in the structure, parallel-indexed to its atoms.
     *        No atom is given any if implicit hydrogens are disabled, or if the structure cannot support them. 
     */
    std::vector<ImplicitHydrogens> get_implicit_hydrogens(const PDBStructure& structure) {
        std::vector<ImplicitHydrogens> hydrogens(structure.atoms.size());
        if (!settings::molecule::implicit_hydrogens) {return hydrogens;}

        // a sub-step of loading the structure, so its messages nest under the reader output
        console::increment_indent guard;

        // hydrogens kept from the file are used as they are; only a structure without any gets them implicitly
        if (structure.has_explicit_hydrogens) {
            if (!settings::general::keep_hydrogens) {
                console::print_warning("PDBStructure::reduced_representation: The molecule already contains explicit hydrogen atoms. Skipping implicit addition.");
            }
            return hydrogens;
        }

        const bool neutron = settings::scattering::radiation == settings::scattering::Radiation::Neutron;
        if (!structure.supports_implicit_hydrogens) {
            if (neutron) {
                console::print_warning(
                    "PDBStructure::reduced_representation: This structure has no hydrogens, and lacks the residue and atom naming required to add them implicitly. "
                    "If the molecule has hydrogens, add them to the structure file: they dominate neutron scattering."
                );
            } else {
                console::print_text("PDBStructure::reduced_representation: This structure does not carry the residue and atom naming required to assign implicit hydrogens. Skipping.");
            }
            return hydrogens;
        }

        int unknown_res_count = 0;
        console::print_text("Adding implicit hydrogens to the molecule.");
        console::increment_indent guard_step; // unknown residues are reported while looking them up
        if (neutron) {
            console::print_warning(
                "PDBStructure::reduced_representation: Implicit hydrogens lose the orientation of each hydrogen, which neutrons resolve, "
                "so the results may have a non-negligible error even at relatively small q (see https://ausaxs.github.io/applications/sans-hydrogens/). "
                "For accurate results, add explicit hydrogens to the structure file (in D2O, deuterium on the exchangeable sites) and keep them with 'hydrogens --keep'."
            );
        }
        for (int i = 0; i < static_cast<int>(structure.atoms.size()); ++i) {
            const auto& a = structure.atoms[i];

            // verify that the residue is valid, otherwise the lookups below will throw
            if (!constants::hydrogen_atoms::residues.load(a.resName)) {++unknown_res_count; continue;}
            try {
                auto group = constants::symbols::get_atomic_group(a.resName, a.name, a.element);
                hydrogens[i].group = group;
                if (!form_factor::has_implicit_hydrogens(form_factor::get_type(a.element, group))) {
                    hydrogens[i].count = constants::hydrogen_atoms::residues.get_hydrogens(a.resName, a.name, a.element);
                }
            } catch (const except::base&) {
                throw except::invalid_argument(
                    "PDBStructure::reduced_representation: Unknown atom name \"" + a.name + "\" in residue \"" + a.resName + "\"" 
                    "(element: " + constants::symbols::to_string(a.element) + ", serial: " + std::to_string(a.serial) + "). "
                    "Use --allow-unknown-atoms to continue anyway, or disable implicit hydrogens with the 'hydrogens --keep' subcommand."
                );
            }
        }

        if (unknown_res_count != 0) {
            std::string msg = "PDBStructure::reduced_representation: Molecule contains " + std::to_string(unknown_res_count) + " atoms with unknown residues.";
            if (!settings::molecule::allow_unknown_residues) {
                msg += " Disable implicit hydrogens with the 'hydrogens --keep' subcommand, or use --allow-unknown-residues to continue anyway.";
                throw except::io_error(msg);
            }
            console::print_warning(msg + " Implicit hydrogens will be SKIPPED for these atoms.");
        }
        update_geometry_dependent_form_factors(structure, hydrogens);
        return hydrogens;
    }
}

PDBStructure::_res PDBStructure::reduced_representation() const {
    PDBStructure::_res res;
    res.atoms.reserve(atoms.size());
    res.waters.reserve(waters.size());

    data::AtomMetadata md;
    md.backbone.emplace().reserve(atoms.size());
    md.residue_seq.emplace().reserve(atoms.size());
    md.chain_id.emplace().reserve(atoms.size());
    md.occupancy.emplace().reserve(atoms.size());
    md.atom_name.emplace().reserve(atoms.size());
    md.residue_name.emplace().reserve(atoms.size());
    md.element.emplace().reserve(atoms.size());
    md.implicit_h.emplace().reserve(atoms.size());

    const auto hydrogens = get_implicit_hydrogens(*this);
    for (int i = 0; i < static_cast<int>(atoms.size()); ++i) {
        const auto& a = atoms[i];
        assert(a.element != constants::atom_t::unknown && "PDBStructure::reduced_representation: encountered an atom whose element was never set.");
        res.atoms.emplace_back(a.coords, form_factor::get_type(a.element, hydrogens[i].group), 0); // the weight depends on the probe, so it is left to the Body

        data::backbone_t bt = data::backbone_t::none;
        if      (a.element == constants::atom_t::C && a.name == "CA") {bt = data::backbone_t::c_alpha;}
        else if (a.element == constants::atom_t::N && a.name == "N")  {bt = data::backbone_t::n;}
        else if (a.element == constants::atom_t::C && a.name == "C")  {bt = data::backbone_t::c;}
        else if (a.element == constants::atom_t::O && a.name == "O")  {bt = data::backbone_t::o;}
        md.backbone->emplace_back(bt);
        md.residue_seq->emplace_back(a.resSeq);
        md.chain_id->emplace_back(a.chainID);
        md.atom_name->emplace_back(a.name);
        md.residue_name->emplace_back(a.resName);
        md.occupancy->emplace_back(static_cast<float>(a.occupancy));
        md.element->emplace_back(a.element);
        md.implicit_h->emplace_back(static_cast<float>(hydrogens[i].count));
    }

    res.metadata = std::move(md);

    for (const auto& w : waters) {
        res.waters.emplace_back(w.coords);
    }
    return res;
}

bool PDBStructure::operator==(const PDBStructure& rhs) const = default;

#define FAILURE_MSG false
#if FAILURE_MSG
    #include <iostream>
#endif
bool PDBStructure::equals_content(const PDBStructure& rhs) const {
    if (atoms.size() != rhs.atoms.size()) {
        #if FAILURE_MSG
            std::cout << "atoms.size() != rhs.atoms.size()" << std::endl;
        #endif
        return false;
    }

    if (waters.size() != rhs.waters.size()) {
        #if FAILURE_MSG
            std::cout << "waters.size() != rhs.waters.size()" << std::endl;
        #endif
        return false;
    }

    for (int i = 0; i < static_cast<int>(atoms.size()); i++) {
        if (!atoms[i].equals_content(rhs.atoms[i])) {
            #if FAILURE_MSG
                std::cout << "!atoms[" << i << "].equals_content(rhs.atoms[" << i << "])" << std::endl;
            #endif
            return false;
        }
    }

    for (int i = 0; i < static_cast<int>(waters.size()); i++) {
        if (!waters[i].equals_content(rhs.waters[i])) {
            #if FAILURE_MSG
                std::cout << "!waters[" << i << "].equals_content(rhs.waters[" << i << "])" << std::endl;
            #endif
            return false;
        }
    }

    return true;    
}