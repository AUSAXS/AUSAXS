// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#include <rigidbody/constraints/Anchor.h>

#include <data/Body.h>
#include <data/Molecule.h>
#include <math/MatrixUtils.h>
#include <rigidbody/Rigidbody.h>
#include <rigidbody/detail/SystemSpecification.h>

using namespace ausaxs;
using namespace ausaxs::rigidbody::constraints;

Vector3<double> Anchor::position(const Rigidbody& rigidbody) const {
    const auto& params = rigidbody.conformation->absolute_parameters.parameters[ibody];
    Vector3<double> point = matrix::rotation_matrix(params.rotation)*local + params.translation;
    if (isymmetry == -1) {return point;}

    // copies are generated about the body's centre of mass, which is at the absolute translation
    return rigidbody.molecule.get_body(ibody).symmetry().get_transform(isymmetry, params.translation, ireplica)(point);
}

Anchor Anchor::at_atom(const Rigidbody& rigidbody, int ibody, int iatom, int isymmetry, int ireplica) {
    return {
        .ibody = ibody,
        .local = rigidbody.conformation->initial_conformation[ibody].get_atom(iatom).coordinates(),
        .isymmetry = isymmetry,
        .ireplica = ireplica
    };
}

Anchor Anchor::at_centre(int ibody, int isymmetry, int ireplica) {
    return {.ibody = ibody, .local = {0, 0, 0}, .isymmetry = isymmetry, .ireplica = ireplica};
}
