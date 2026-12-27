// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#include <rigidbody/selection/ParameterMask.h>

#include <data/symmetry/CompositeSymmetry.h>

#include <cassert>

using namespace ausaxs::rigidbody::selection;

void ParameterMask::restrict_to(const parameter::ParameterAmplitudes& amplitudes) {
    ParameterMask restricted = *this;
    restricted.real_translation = real_translation && amplitudes.translation != 0;
    restricted.real_rotation    = real_rotation    && amplitudes.rotation != 0;
    restricted.sym_translation  = sym_translation  && amplitudes.symmetry_translation != 0;
    restricted.sym_axis         = sym_axis         && amplitudes.symmetry_rotation != 0;

    // an empty mask cannot be applied. Keeping the original gives a step of zero length instead
    if (restricted.real_translation || restricted.real_rotation || restricted.sym_translation || restricted.sym_axis) {*this = restricted;}
}

void ParameterMask::apply(parameter::BodyTransformParametersRelative& params) const {
    assert(
        (real_translation || real_rotation || sym_translation || sym_axis)
        && "ParameterMask::apply: all mask fields are false — nothing will be optimized."
    );

    if (!real_translation) {params.translation = std::nullopt;}
    if (!real_rotation)    {params.rotation    = std::nullopt;}

    if (params.symmetry_pars.has_value()) {
        if (!sym_translation && !sym_axis) {params.symmetry_pars = std::nullopt;}
        else {
            auto& symmetries = params.symmetry_pars.value();
            assert(
                (!target_symmetry.has_value() || *target_symmetry < static_cast<int>(symmetries.size()))
                && "ParameterMask::apply: target_symmetry is out of range for the generated parameters."
            );

            for (int i = 0; i < static_cast<int>(symmetries.size()); ++i) {
                // a targeted mask freezes every symmetry but the targeted one; an untargeted one treats them all alike
                bool active = !target_symmetry.has_value() || i == *target_symmetry;
                bool translate = sym_translation && active;
                bool rotate = sym_axis && active;

                // recurse into composite sub-symmetries; they have no contiguous span of their own
                symmetry::for_each_leaf(*symmetries[i], [&](symmetry::ISymmetry& leaf) {
                    if (!translate) {for (auto& t : leaf.span_translation()) {t = 0;}}
                    if (!rotate) {for (auto& r : leaf.span_rotation()) {r = 0;}}
                });
            }
        }
    }
}
