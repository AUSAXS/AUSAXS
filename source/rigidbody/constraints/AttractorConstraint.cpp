// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#include <rigidbody/constraints/AttractorConstraint.h>

#include <rigidbody/constraints/DistanceConstraintFunctions.h>

using namespace ausaxs::rigidbody::constraints;

AttractorConstraint::AttractorConstraint(
    observer_ptr<const Rigidbody> rigidbody, double target_distance, int ibody1, int ibody2, std::pair<int, int> isym1, std::pair<int, int> isym2
) : DistanceConstraint(
        rigidbody, 
        Anchor::nearest_centre(*rigidbody, ibody1, isym1.first, isym1.second), 
        Anchor::nearest_centre(*rigidbody, ibody2, isym2.first, isym2.second), 
        functions::attractor
    )
{
    d_target = target_distance;
}
