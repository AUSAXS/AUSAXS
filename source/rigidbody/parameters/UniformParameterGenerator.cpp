// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#include <rigidbody/parameters/UniformParameterGenerator.h>

#include <data/symmetry/CompositeSymmetry.h>
#include <math/Vector3.h>
#include <rigidbody/Rigidbody.h>
#include <rigidbody/detail/SystemSpecification.h>

#include <cassert>

using namespace ausaxs;
using namespace ausaxs::rigidbody::parameter;

BodyTransformParametersRelative UniformParameterGenerator::next(int ibody) {
    double scaling = decay_strategy->next();
    assert(ibody < static_cast<int>(rigidbody->conformation->absolute_parameters.parameters.size()) && "ibody out of bounds");
    // every component is drawn, and those that should not move this step are masked out afterwards
    BodyTransformParametersRelative params;
    params.translation = draw_isotropic(draw(amplitudes.translation)*scaling, amplitudes.translation_axes);
    params.rotation = draw_isotropic(draw(amplitudes.rotation)*scaling, amplitudes.rotation_axes);

    // assign a random delta to every leaf sub-symmetry. The rotation is an angle in radians whatever the symmetry stores internally, so the symmetry is
    // asked to express it in its own parameters. This may depend on its current rotation, so it is read off before anything is written.
    auto randomize = [&](ausaxs::symmetry::ISymmetry& leaf) {
        auto rotation = leaf.rotation_from_angle(draw(amplitudes.symmetry_rotation)*scaling, draw_direction());
        auto t = leaf.span_translation(), r = leaf.span_rotation();
        assert((r.empty() || r.size() == 3) && "UniformParameterGenerator::next: unexpected rotation parameter count.");
        auto translation = draw_isotropic(draw(amplitudes.symmetry_translation)*scaling, static_cast<int>(t.size()));
        for (int i = 0; i < static_cast<int>(t.size()); ++i) {t[i] = translation[i];}
        for (int i = 0; i < static_cast<int>(r.size()); ++i) {r[i] = rotation[i];}
    };
    params.symmetry_pars.emplace();
    for (const auto& symmetry : rigidbody->conformation->absolute_parameters.parameters[ibody].symmetry_pars) {
        ausaxs::symmetry::for_each_leaf(*params.symmetry_pars->emplace_back(symmetry->clone()), randomize);
    }
    return params;
}
