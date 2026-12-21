// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#include <rigidbody/selection/RandomConstraintSelect.h>

#include <rigidbody/Rigidbody.h>
#include <rigidbody/constraints/ConstraintManager.h>
#include <rigidbody/constraints/DistanceConstraint.h>
#include <utility/Exceptions.h>
#include <utility/Random.h>

#include <cassert>
#include <random>
#include <utility>

using namespace ausaxs::rigidbody::selection;

RandomConstraintSelect::RandomConstraintSelect(observer_ptr<const Rigidbody> rigidbody) : BodySelectStrategy(rigidbody) {}

RandomConstraintSelect::~RandomConstraintSelect() = default;

BodySelectStrategy::Target RandomConstraintSelect::next(const ParameterMask& mask) {
    // a symmetry-only mask freezes the pose, so there is nothing for a constraint to propagate; draw from the drivable symmetry slots instead
    if (symmetry_only(mask)) {return random_symmetry_target();}

    // constraints connect two bodies, so deleting bodies down to a point where none remain connected empties this list
    if (rigidbody->constraints->discoverable_constraints.empty()) {
        throw except::invalid_argument("RandomConstraintSelect::next: No constraints to select from.");
    }

    // rebuild the distribution each call against the live constraint count
    std::uniform_int_distribution<int> distribution(0, static_cast<int>(rigidbody->constraints->discoverable_constraints.size())-1);
    int iconstraint = distribution(random::generator());
    const auto& constraint = rigidbody->constraints->discoverable_constraints[iconstraint];
    int ibody = constraint->get_anchor1().body.body;

    // find the index of the constraint in the list of constraints for the body
    for (int i = 0; i < static_cast<int>(rigidbody->constraints->get_body_constraints(ibody).size()); i++) {
        // address comparison since the DistanceConstraint comparison operator is a weak equality comparing only its contents
        if (rigidbody->constraints->get_body_constraints(ibody).at(i) == constraint.get()) {
            return {.ibody=ibody, .iconstraint=i, .isymmetry=-1};
        }
    }
    assert(false && "RandomConstraintSelect::next: Constraint not found");
    std::unreachable();
}