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
    const auto& params = rigidbody.conformation->absolute_parameters.parameters[body.body];
    Vector3<double> point = matrix::rotation_matrix(params.rotation)*local + params.translation;
    if (body.symmetry == -1) {return point;}

    // copies are generated about the body's centre of mass, which is at the absolute translation
    return rigidbody.molecule.get_body(body.body).symmetry().get_transform(body.symmetry, params.translation, body.replica)(point);
}

Anchor Anchor::at_atom(const Rigidbody& rigidbody, detail::BodySymmetrySelector body, int iatom) {
    return {.body = body, .local = rigidbody.conformation->initial_conformation[body.body].get_atom(iatom).coordinates()};
}

Anchor Anchor::at_centre(detail::BodySymmetrySelector body) {
    return {.body = body, .local = {0, 0, 0}};
}
