// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#include <rigidbody/constraints/DistanceConstraintAtom.h>

#include <data/Body.h>
#include <data/Molecule.h>
#include <rigidbody/Rigidbody.h>
#include <rigidbody/constraints/DistanceConstraintFunctions.h>
#include <utility/Exceptions.h>

using namespace ausaxs;
using namespace ausaxs::rigidbody::constraints;

namespace {
    Anchor atom_anchor(const ausaxs::rigidbody::Rigidbody& rigidbody, int ibody, int iatom, std::pair<int, int> isym) {
        if (iatom < 0 || iatom >= rigidbody.molecule.get_body(ibody).size_atom()) {
            throw except::invalid_argument("DistanceConstraintAtom::DistanceConstraintAtom: Invalid atom index " + std::to_string(iatom) + " for body " + std::to_string(ibody));
        }
        return Anchor::at_atom(rigidbody, ibody, iatom, isym.first, isym.second);
    }
}

DistanceConstraintAtom::DistanceConstraintAtom(
    observer_ptr<const Rigidbody> rigidbody, int ibody1, int iatom1, int ibody2, int iatom2, std::pair<int, int> isym1, std::pair<int, int> isym2
) : DistanceConstraint(rigidbody, atom_anchor(*rigidbody, ibody1, iatom1, isym1), atom_anchor(*rigidbody, ibody2, iatom2, isym2), functions::quartic) {
    if (ibody1 == ibody2) {
        throw except::invalid_argument("DistanceConstraintAtom::DistanceConstraintAtom: Cannot create a constraint between atoms in the same body!");
    }
}
