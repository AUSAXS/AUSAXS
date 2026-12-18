// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#include <rigidbody/constraints/DistanceConstraint.h>

#include <utility>

using namespace ausaxs;
using namespace ausaxs::rigidbody::constraints;

DistanceConstraint::DistanceConstraint(observer_ptr<const Rigidbody> rigidbody, Anchor anchor1, Anchor anchor2, Penalty penalty)
    : DistanceConstraint(rigidbody, anchor1, anchor2, 0, std::move(penalty))
{
    d_target = distance();
}

DistanceConstraint::DistanceConstraint(observer_ptr<const Rigidbody> rigidbody, Anchor anchor1, Anchor anchor2, double target_distance, Penalty penalty)
    : rigidbody(rigidbody), anchor1(anchor1), anchor2(anchor2), d_target(target_distance), penalty(std::move(penalty))
{}

double DistanceConstraint::evaluate() const {
    return penalty(distance(), d_target);
}

double DistanceConstraint::distance() const {
    return anchor1.position(*rigidbody).distance(anchor2.position(*rigidbody));
}

const Anchor& DistanceConstraint::get_anchor1() const {return anchor1;}
const Anchor& DistanceConstraint::get_anchor2() const {return anchor2;}
double DistanceConstraint::get_target_distance() const {return d_target;}
