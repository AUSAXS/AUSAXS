// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#include <rigidbody/constraints/RepellerConstraint.h>

#include <rigidbody/constraints/DistanceConstraintFunctions.h>

using namespace ausaxs::rigidbody::constraints;

RepellerConstraint::RepellerConstraint(
    observer_ptr<const Rigidbody> rigidbody, double target_distance, detail::BodySymmetrySelector body1, detail::BodySymmetrySelector body2
) : DistanceConstraint(
        rigidbody, 
        Anchor::at_centre(body1), 
        Anchor::at_centre(body2), 
        functions::repeller
    )
{
    d_target = target_distance;
}
