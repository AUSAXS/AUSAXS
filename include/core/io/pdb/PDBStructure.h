// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#pragma once

#include <data/DataFwd.h>
#include <data/atoms/AtomFF.h>
#include <data/atoms/AtomMetadata.h>
#include <data/atoms/Water.h>
#include <io/pdb/Footer.h>
#include <io/pdb/Header.h>
#include <io/pdb/PDBAtom.h>
#include <io/pdb/PDBFwd.h>
#include <io/pdb/PDBWater.h>
#include <io/pdb/Terminate.h>
#include <utility/TypeTraits.h>

#include <string>
#include <vector>

namespace ausaxs::io::pdb {
    /**
     * @brief An abstract representation of an input PDBStructure. Handles both reading and writing of PDBStructures, and also stores the relevant PDBStructure data. 
     */
    class PDBStructure {
        struct _res {
            std::vector<data::AtomFF> atoms;                //< the atom weights are left unset, since they depend on the probe; data::Body derives them from the metadata
            std::vector<data::Water> waters;
            std::optional<data::AtomMetadata> metadata;     //< parallel-indexed to atoms
        };

        public:
            PDBStructure();
            ~PDBStructure();

            /**
             * @brief Construct a new PDBStructure based on two vectors of atoms. 
             * 
             * @param atoms A vector containing the constituent atoms of the molecule. 
             * @param waters A vector containing the water molecules for an existing hydration layer. 
             */
            PDBStructure(const std::vector<PDBAtom>& atoms, const std::vector<PDBWater>& waters);

            /**
             * @brief Construct a new PDBStructure based on two vectors of atoms. 
             * 
             * @param atoms A vector containing the constituent atoms of the molecule. 
             * @param waters A vector containing the water molecules for an existing hydration layer. 
             * @param header The header of this PDBStructure. 
             * @param footer The footer of this PDBStructure. 
             * @param terminate The terminate of this PDBStructure. 
             */
            PDBStructure(const std::vector<PDBAtom>& atoms, const std::vector<PDBWater>& waters, Header header, Footer footer, Terminate terminate);

            PDBStructure(const data::Body& body);
            PDBStructure(const data::Molecule& molecule);

            /**
             * @brief Update the contents of this PDBStructure.
             * @param patoms The new constituent atoms of the molecule. 
             * @param hatoms The new hydration layer. 
             */
            void update(std::vector<PDBAtom>& patoms, std::vector<PDBWater>& hatoms);

            /** 
             * @brief Add an Atom record to this PDBStructure. 
             *        Only one conformer of a residue with alternate locations is kept: the more occupied one, the one already present on ties.
             * @param a The Atom record to be added.
             */
            void add(const PDBAtom& a);

            /** 
             * @brief Add an Atom record to this PDBStructure. 
             *        Only one conformer of a residue with alternate locations is kept: the more occupied one, the one already present on ties.
             * @param a The Atom record to be added.
             */
            void add(PDBAtom&& a);

            /** 
             * @brief Add a Hetatom record to this PDBStructure. 
             *        Only one conformer of a residue with alternate locations is kept: the more occupied one, the one already present on ties.
             * @param w The Hetatom record to be added. 
             */
            void add(const PDBWater& w);

            /** 
             * @brief Add a Hetatom record to this PDBStructure. 
             *        Only one conformer of a residue with alternate locations is kept: the more occupied one, the one already present on ties.
             * @param w The Hetatom record to be added. 
             */
            void add(PDBWater&& w);

            /**
             * @brief Add a Terminate record to this PDBStructure. 
             * @param t The Terminate record to be added. 
             */
            void add(const Terminate& t);

            /**
             * @brief Add a header or footer record to this PDBStructure. 
             * 
             * @param type HEADER or FOOTER.
             * @param s The text string to be added. 
             */
            void add(const RecordType& type, const std::string& s);

            /**
             * @brief Internally updates the consistency of the currently stored data. This ensures this object is in a valid
             *        state for printing. 
             */
            void refresh();

            bool operator==(const PDBStructure& rhs) const;

            bool equals_content(const PDBStructure& rhs) const;

            /**
             * @brief Get the reduced representation of this structure. 
             *        Atomic scattering weights are only assigned by the data::Body constructor. 
             */
            _res reduced_representation() const;

            Header header;
            Footer footer;
            Terminate terminate;
            std::vector<PDBAtom> atoms;
            std::vector<PDBWater> waters;
            bool supports_implicit_hydrogens = true;

            // Whether the atoms include hydrogens.
            bool has_explicit_hydrogens = false;
    };
}