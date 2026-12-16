// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#include <rigidbody/constraints/DistanceConstraintCM.h>

#include <rigidbody/constraints/DistanceConstraintFunctions.h>

using namespace ausaxs::rigidbody::constraints;

DistanceConstraintCM::DistanceConstraintCM(observer_ptr<const Rigidbody> rigidbody, detail::BodySymmetrySelector body1, detail::BodySymmetrySelector body2)
    : DistanceConstraint(rigidbody, Anchor::at_centre(body1), Anchor::at_centre(body2), functions::quartic)
{}
