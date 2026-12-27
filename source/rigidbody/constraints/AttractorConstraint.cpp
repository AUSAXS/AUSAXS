// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#include <rigidbody/constraints/AttractorConstraint.h>

#include <data/Body.h>
#include <rigidbody/Rigidbody.h>
#include <rigidbody/constraints/DistanceConstraintFunctions.h>
#include <rigidbody/detail/SystemSpecification.h>

#include <algorithm>

using namespace ausaxs::rigidbody::constraints;

namespace {
    // The radius of the sphere enclosing a body in any orientation, plus a margin for a contact through the hydration shells.
    double contact_radius(const ausaxs::rigidbody::Rigidbody& rigidbody, int ibody) {
        constexpr double margin = 3;
        double radius = 0; // the initial conformation has its centre of mass at the origin
        for (const auto& atom : rigidbody.conformation->initial_conformation[ibody].get_atoms()) {
            radius = std::max(radius, atom.coordinates().norm());
        }
        return radius + margin;
    }
}

AttractorConstraint::AttractorConstraint(
    observer_ptr<const Rigidbody> rigidbody, double target_distance, detail::BodySymmetrySelector body1, detail::BodySymmetrySelector body2
) : DistanceConstraint(
        rigidbody, 
        Anchor::at_centre(body1), 
        Anchor::at_centre(body2),
        target_distance,
        functions::attractor
    )
{}

AttractorConstraint::AttractorConstraint(observer_ptr<const Rigidbody> rigidbody, detail::BodySymmetrySelector body1, detail::BodySymmetrySelector body2)
    : AttractorConstraint(rigidbody, contact_radius(*rigidbody, body1.body) + contact_radius(*rigidbody, body2.body), body1, body2)
{}
