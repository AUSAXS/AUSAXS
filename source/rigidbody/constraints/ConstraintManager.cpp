// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#include <rigidbody/constraints/ConstraintManager.h>

#include <data/Molecule.h>
#include <rigidbody/Rigidbody.h>
#include <rigidbody/constraints/DistanceConstraintBond.h>
#include <rigidbody/constraints/OverlapConstraint.h>
#include <rigidbody/constraints/generation/ConstraintGenerationFactory.h>

#include <cassert>
#include <functional>
#include <numeric>

using namespace ausaxs;
using namespace ausaxs::rigidbody::constraints;

ConstraintManager::ConstraintManager(observer_ptr<const Rigidbody> rigidbody) : rigidbody(rigidbody) {
    non_discoverable_constraints.emplace_back(std::make_unique<OverlapConstraint>(&rigidbody->molecule));
}

ConstraintManager::~ConstraintManager() = default;

const std::vector<observer_ptr<DistanceConstraint>>& ConstraintManager::get_body_constraints(int ibody) const {
    refresh();
    assert(distance_constraints_map.contains(ibody));
    return distance_constraints_map.at(ibody);
}

void ConstraintManager::generate_constraints(settings::rigidbody::ConstraintGenerationStrategyChoice choice) {
    generate_constraints(factory::generate_constraints(this, choice));
}

void ConstraintManager::generate_constraints(std::unique_ptr<ConstraintGenerationStrategy> generator) {
    for (auto& constraint : generator->generate()) {
        discoverable_constraints.emplace_back(std::move(constraint));
    }
    invalidate();
}

void ConstraintManager::add_constraint(std::unique_ptr<Constraint> constraint) {
    assert(
        dynamic_cast<OverlapConstraint*>(constraint.get()) == nullptr &&
        "ConstraintManager::add_constraint: An OverlapConstraint is created together with the manager and exactly one may exist; "
        "use OverlapConstraint::set_overlap_function to change its behaviour instead of adding another."
    );
    assert(dynamic_cast<DistanceConstraint*>(constraint.get()) != nullptr && "ConstraintManager::add_constraint: Unknown constraint type.");

    // only bonds link the bodies they join
    if (dynamic_cast<DistanceConstraintBond*>(constraint.get()) != nullptr) {
        discoverable_constraints.emplace_back(static_cast<DistanceConstraintBond*>(constraint.release()));
        invalidate();
        return;
    }
    non_discoverable_constraints.emplace_back(std::move(constraint));
}

double ConstraintManager::evaluate() const {
    double sum = 0;
    sum = std::transform_reduce(
        discoverable_constraints.begin(), discoverable_constraints.end(), sum, std::plus{},
        [] (const std::unique_ptr<DistanceConstraint>& constraint) {
            return constraint->evaluate();
        }
    );
    sum = std::transform_reduce(
        non_discoverable_constraints.begin(), non_discoverable_constraints.end(), sum, std::plus{},
        [] (const std::unique_ptr<Constraint>& constraint) {
            return constraint->evaluate();
        }
    );
    return sum;
}

void ConstraintManager::refresh() const {
    if (!dirty) {return;}
    dirty = false;
    distance_constraints_map.clear();
    for (int i = 0; i < rigidbody->molecule.size_body(); i++) {
        distance_constraints_map[i] = std::vector<observer_ptr<DistanceConstraint>>();
    }

    for (const auto& constraint : discoverable_constraints) {
        assert(distance_constraints_map.contains(constraint->get_anchor1().body.body) && distance_constraints_map.contains(constraint->get_anchor2().body.body));
        distance_constraints_map[constraint->get_anchor1().body.body].emplace_back(constraint.get());
        distance_constraints_map[constraint->get_anchor2().body.body].emplace_back(constraint.get());
    }
}