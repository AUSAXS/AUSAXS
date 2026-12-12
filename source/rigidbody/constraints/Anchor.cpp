// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#include <rigidbody/constraints/Anchor.h>

#include <data/Body.h>
#include <data/Molecule.h>
#include <math/MatrixUtils.h>
#include <rigidbody/Rigidbody.h>
#include <rigidbody/detail/SystemSpecification.h>
#include <utility/Exceptions.h>

#include <limits>

using namespace ausaxs;
using namespace ausaxs::rigidbody::constraints;

Vector3<double> Anchor::position(const Rigidbody& rigidbody) const {
    // each body is rebuilt from its initial conformation, which is centred on its centre of mass, so the absolute
    // translation is where the centre of mass is now
    const auto& params = rigidbody.conformation->absolute_parameters.parameters[ibody];
    const auto& local = rigidbody.conformation->initial_conformation[ibody].get_atom(iatom).coordinates();
    Vector3<double> point = matrix::rotation_matrix(params.rotation)*local + params.translation;
    if (isymmetry == -1) {return point;}
    return rigidbody.molecule.get_body(ibody).symmetry().get_transform(isymmetry, params.translation, ireplica)(point);
}

Anchor Anchor::nearest_centre(const Rigidbody& rigidbody, int ibody, int isymmetry, int ireplica) {
    const auto& body = rigidbody.molecule.get_body(ibody);
    auto cm = body.get_cm();
    double min_distance = std::numeric_limits<double>::max();
    int iatom = -1;
    for (int i = 0; i < body.size_atom(); ++i) {
        if (form_factor::to_atom_type(body.get_atom(i).form_factor_type()) != constants::atom_t::C) {continue;}
        double distance = cm.distance2(body.get_atom(i).coordinates());
        if (distance < min_distance) {
            min_distance = distance;
            iatom = i;
        }
    }
    if (iatom == -1) {
        throw except::invalid_argument("Anchor::nearest_centre: Body " + std::to_string(ibody) + " has no carbon atom to represent its centre of mass.");
    }
    return {.ibody = ibody, .iatom = iatom, .isymmetry = isymmetry, .ireplica = ireplica};
}
