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
    Anchor atom_anchor(const ausaxs::rigidbody::Rigidbody& rigidbody, ausaxs::rigidbody::detail::BodySymmetrySelector body, int iatom) {
        if (iatom < 0 || iatom >= rigidbody.molecule.get_body(body.body).size_atom()) {
            throw except::invalid_argument("DistanceConstraintAtom::DistanceConstraintAtom: Invalid atom index " + std::to_string(iatom) + " for body " + std::to_string(body.body));
        }
        return Anchor::at_atom(rigidbody, body, iatom);
    }
}

DistanceConstraintAtom::DistanceConstraintAtom(
    observer_ptr<const Rigidbody> rigidbody, detail::BodySymmetrySelector body1, int iatom1, detail::BodySymmetrySelector body2, int iatom2
) : DistanceConstraint(rigidbody, atom_anchor(*rigidbody, body1, iatom1), atom_anchor(*rigidbody, body2, iatom2), functions::quartic) {
    if (body1.body == body2.body) {
        throw except::invalid_argument("DistanceConstraintAtom::DistanceConstraintAtom: Cannot create a constraint between atoms in the same body!");
    }
}
