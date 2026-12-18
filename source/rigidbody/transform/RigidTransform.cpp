// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#include <rigidbody/transform/RigidTransform.h>

#include <data/Body.h>
#include <grid/Grid.h>
#include <math/MatrixUtils.h>
#include <rigidbody/Rigidbody.h>
#include <rigidbody/constraints/ConstraintManager.h>
#include <rigidbody/constraints/DistanceConstraint.h>
#include <rigidbody/detail/SystemSpecification.h>
#include <rigidbody/parameters/BodyTransformParametersRelative.h>
#include <rigidbody/transform/BackupBody.h>  // IWYU pragma: keep
#include <rigidbody/transform/TransformGroup.h>

#include <algorithm>
#include <functional>
#include <numeric>
#include <unordered_set>

using namespace ausaxs::rigidbody::transform;

RigidTransform::RigidTransform(observer_ptr<Rigidbody> rigidbody) : TransformStrategy(rigidbody) {}

RigidTransform::~RigidTransform() = default;

void RigidTransform::apply(
    const parameter::BodyTransformParametersRelative& par, observer_ptr<const constraints::DistanceConstraint> constraint, int ibody
) {
    auto group = get_connected(constraint);
    backup(group); //? can be move-optimized?

    // the symmetry deltas were generated from body ibody's own symmetry list, so ibody is the only body they can be applied to. Only one branch of the
    // constraint is transformed, so ibody may well sit outside the group, in which case it needs its own backup entry and grid round-trip - the grid tracks
    // the symmetry copies of every body, so changing them invalidates its contribution. The entry is appended so bodybackup stays parallel to group.bodies.
    bool symmetry_outside_group = par.symmetry_pars.has_value() && std::ranges::find(group.indices, ibody) == group.indices.end();

    // remove bodies from grid since it does not track transforms
    auto* grid = rigidbody->molecule.get_grid();
    for (auto & body : group.bodies) {grid->remove(*body);}
    if (symmetry_outside_group) {
        bodybackup.emplace_back(
            rigidbody->molecule.get_body(ibody), ibody, rigidbody->conformation->absolute_parameters.parameters[ibody]
        );
        grid->remove(rigidbody->molecule.get_body(ibody));
    }

    // compute new absolute transform parameters for the bodies
    if (par.rotation.has_value()) {
        auto dR = matrix::rotation_matrix(par.rotation.value());
        for (int i = 0; i < static_cast<int>(group.bodies.size()); ++i) {
            auto& body_params = rigidbody->conformation->absolute_parameters.parameters[group.indices[i]];
            body_params.transform(group.pivot, dR);
        }
    } if (par.translation.has_value()) {
        for (int i = 0; i < static_cast<int>(group.bodies.size()); ++i) {
            auto& body_params = rigidbody->conformation->absolute_parameters.parameters[group.indices[i]];
            body_params.transform(par.translation.value());
        }
    }

    // reconstruct bodies from initial conformation using absolute parameters
    if (par.rotation.has_value() || par.translation.has_value()) {
        for (int i = 0; i < static_cast<int>(group.bodies.size()); ++i) {
            int igroup = group.indices[i];
            auto& body_params = rigidbody->conformation->absolute_parameters.parameters[igroup];
            *group.bodies[i] = rigidbody->conformation->initial_conformation[igroup];
            rotate_and_translate(matrix::rotation_matrix(body_params.rotation), body_params.translation, group.bodies[i]->get_cm(), *group.bodies[i]);
            restore_symmetry(igroup); // rebuilding from the initial conformation also reset the symmetries, so put the accumulated values back
        }
    } // no transformation: nothing has touched the bodies, so they are already in the right state and are left alone

    // apply the symmetry deltas to the body they were generated for
    if (par.symmetry_pars.has_value()) {apply_symmetry_delta(ibody, par.symmetry_pars.value());}

    // re-add bodies and refresh grid
    rigidbody->refresh_grid();
    // refresh_grid may reallocate the grid, so re-fetch the pointer
    for (auto & bodie : group.bodies) {rigidbody->molecule.get_grid()->add(*bodie);}
    if (symmetry_outside_group) {rigidbody->molecule.get_grid()->add(rigidbody->molecule.get_body(ibody));}
}

TransformGroup RigidTransform::get_connected(observer_ptr<const constraints::DistanceConstraint> pivot) {
    // explore the graph of bodies connected to 'ibody'
    std::function<void(int, std::unordered_set<int>&)> explore_branch = [&] (int ibody, std::unordered_set<int>& indices) {
        // if we've already explored this branch, return
        if (indices.contains(ibody)) {
            return;
        }
        // otherwise, add this body to the list of explored bodies
        indices.insert(ibody);

        // explore all bodies connected to this body
        for (const auto& constraint : rigidbody->constraints->get_body_constraints(ibody)) {
            if (constraint->get_anchor1().body.body == ibody) {
                explore_branch(constraint->get_anchor2().body.body, indices);
            } else {
                explore_branch(constraint->get_anchor1().body.body, indices);
            }
        }
        return;
    };

    // explore all branches
    std::unordered_set<int> _path1({static_cast<int>(pivot->get_anchor2().body.body)});
    std::unordered_set<int> _path2({static_cast<int>(pivot->get_anchor1().body.body)});
    explore_branch(pivot->get_anchor1().body.body, _path1);
    explore_branch(pivot->get_anchor2().body.body, _path2);
    _path1.erase(static_cast<int>(pivot->get_anchor2().body.body));
    _path2.erase(static_cast<int>(pivot->get_anchor1().body.body));
    std::vector<int> path1(_path1.begin(), _path1.end());
    std::vector<int> path2(_path2.begin(), _path2.end());

    // if the paths are the same length, we just return the pivot as the only body in the group
    if (path1.size() == path2.size() && path1 == path2) {
        return TransformGroup(
            {&rigidbody->molecule.get_body(static_cast<int>(pivot->get_anchor1().body.body))}, 
            {static_cast<int>(pivot->get_anchor1().body.body)}, 
            pivot, 
            pivot->get_anchor1().position(*rigidbody)
        );
    }

    // create a vector of pointers to the bodies in the paths
    std::vector<observer_ptr<data::Body>> bodies1, bodies2;
    for (const auto& ibody : path1) {bodies1.push_back(&rigidbody->molecule.get_body(ibody));}
    for (const auto& ibody : path2) {bodies2.push_back(&rigidbody->molecule.get_body(ibody));}

    // check if the system is overconstrained
    if (0.5*rigidbody->molecule.size_body() < static_cast<double>(path1.size()) && 0.5*rigidbody->molecule.size_body() < static_cast<double>(path2.size())) {
        throw except::size_error("RigidTransform::get_connected: The system is overconstrained. Use a different TransformStrategy.");
    }

    int N1 = std::transform_reduce(path1.begin(), path1.end(), 0, std::plus{}, [&] (int ibody) {
        return rigidbody->molecule.get_body(ibody).size_atom();
    });
    int N2 = std::transform_reduce(path2.begin(), path2.end(), 0, std::plus{}, [&] (int ibody) {
        return rigidbody->molecule.get_body(ibody).size_atom();
    });

    // return the path with the least atoms, since that will be the cheapest to transform
    if (N1 < N2) {
        return {std::move(bodies1), std::move(path1), pivot, pivot->get_anchor2().position(*rigidbody)};
    }
    return {std::move(bodies2), std::move(path2), pivot, pivot->get_anchor1().position(*rigidbody)};
}