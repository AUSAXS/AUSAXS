// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#include <rigidbody/constraints/DistanceConstraint.h>

using namespace ausaxs;
using namespace ausaxs::rigidbody::constraints;

DistanceConstraint::DistanceConstraint(observer_ptr<const Rigidbody> rigidbody, Anchor anchor1, Anchor anchor2, Penalty penalty)
    : rigidbody(rigidbody), anchor1(anchor1), anchor2(anchor2), d_target(0), penalty(penalty)
{
    d_target = distance();
}

double DistanceConstraint::evaluate() const {
    return penalty(distance(), d_target);
}

double DistanceConstraint::distance() const {
    return anchor1.position(*rigidbody).distance(anchor2.position(*rigidbody));
}
