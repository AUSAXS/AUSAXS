// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#include <rigidbody/selection/BodySelectStrategy.h>

#include <rigidbody/Rigidbody.h>
#include <rigidbody/constraints/ConstraintManager.h>
#include <rigidbody/parameters/ParameterGenerationStrategy.h>
#include <rigidbody/selection/ParameterMaskStrategy.h>
#include <rigidbody/selection/SymmetryTargets.h>
#include <utility/Random.h>

#include <algorithm>
#include <cassert>
#include <random>
#include <string>
#include <string_view>

using namespace ausaxs::rigidbody::selection;

BodySelectStrategy::BodySelectStrategy(observer_ptr<const Rigidbody> rigidbody) : rigidbody(rigidbody) {}

int BodySelectStrategy::size_body() const {
    return rigidbody->molecule.size_body();
}

bool BodySelectStrategy::symmetry_only(const ParameterMask& mask) {
    return !mask.real_translation && !mask.real_rotation;
}

const std::vector<SymmetryTargets::Slot>& BodySelectStrategy::symmetry_candidates() const {
    return rigidbody->symmetry_targets->all();
}

const std::vector<int>& BodySelectStrategy::symmetry_candidates(int ibody) const {
    return rigidbody->symmetry_targets->body_targets(ibody);
}

// the two helpers below wrap a slot as {ibody, -1, isymmetry}: driving a symmetry leaves the host body's own atoms where they are, so the move has no rigid
// group to propagate to and thus never carries a constraint. The empty-pool case is an assert rather than a throw because validate already rejects it with a
// user-facing diagnostic when the script is parsed; reaching it here means a caller went around that check.

BodySelectStrategy::Target BodySelectStrategy::random_symmetry_target() const {
    const auto& candidates = symmetry_candidates();
    assert(!candidates.empty() && "BodySelectStrategy::random_symmetry_target: no drivable symmetry to draw from.");
    std::uniform_int_distribution<std::size_t> distribution(0, candidates.size()-1);
    const auto& slot = candidates[distribution(random::generator())];
    return {.ibody=slot.ibody, .iconstraint=-1, .isymmetry=static_cast<int>(slot.isymmetry)};
}

BodySelectStrategy::Target BodySelectStrategy::next_symmetry_target(std::size_t& cursor) const {
    const auto& candidates = symmetry_candidates();
    assert(!candidates.empty() && "BodySelectStrategy::next_symmetry_target: no drivable symmetry to step through.");

    // wrap on entry rather than after the increment: the pool can shrink between calls, so the cursor left behind last time may already be out of range
    cursor %= candidates.size();
    const auto& slot = candidates[cursor++];
    return {.ibody=slot.ibody, .iconstraint=-1, .isymmetry=static_cast<int>(slot.isymmetry)};
}

int BodySelectStrategy::random_constraint(int ibody) const {
    int N = static_cast<int>(rigidbody->constraints->get_body_constraints(ibody).size());
    if (N == 0) {return -1;}
    if (N == 1) {return 0;}
    std::uniform_int_distribution<int> distribution(0, N-1);
    return distribution(random::generator());
}

BodySelectStrategy::SelectionResult BodySelectStrategy::next_mask() {
    // components with zero amplitude are masked out before the target is chosen, so that only bodies which can move are selected
    auto mask = mask_strategy.next();
    mask.restrict_to(rigidbody->parameter_generator->get_amplitudes());
    assert(!mask.empty() && "BodySelectStrategy::next_mask: every component of the mask has zero amplitude.");
    assert((!symmetry_only(mask) || can_drive_symmetry()) && "BodySelectStrategy::next_mask: a symmetry-only step has no symmetry to drive.");

    auto target = next(mask);

    // a target naming an undrivable slot would spend the whole iteration - hydration, histogram, fit - on a move that cannot change anything, and would do so
    // silently. Enforce here rather than in each strategy, so a new one cannot get it wrong unnoticed.
    assert(
        (target.isymmetry < 0 || [&] {
            const auto& drivable = symmetry_candidates(target.ibody);
            return std::ranges::find(drivable, static_cast<int>(target.isymmetry)) != drivable.end();
        }())
        && "BodySelectStrategy::next_mask: the strategy selected a symmetry that cannot be driven."
    );

    // the selector is the authority on which symmetry moves; the mask merely carries that decision to ParameterMask::apply
    if (0 <= target.isymmetry) {mask.target_symmetry = target.isymmetry;}
    return {.ibody=target.ibody, .iconstraint=target.iconstraint, .mask=std::move(mask)};
}

bool BodySelectStrategy::can_drive_symmetry() const {
    return !symmetry_candidates().empty();
}

std::optional<std::string> BodySelectStrategy::validate(const parameter::ParameterAmplitudes& amplitudes) const {
    for (const auto& mask : mask_strategy.masks) {
        auto restricted = mask;
        restricted.restrict_to(amplitudes);
        if (restricted.empty()) {
            std::string components;
            auto add = [&components] (bool active, std::string_view name) {
                if (active) {components += (components.empty() ? "\"" : " or \"") + std::string(name) + "\"";}
            };
            add(mask.real_translation, "translate");
            add(mask.real_rotation, "rotate");
            add(mask.sym_translation, "sym_translate");
            add(mask.sym_axis, "sym_rotate");
            return "Some steps can only move by " + components + ", which has no amplitude.";
        }
        if (symmetry_only(restricted) && !can_drive_symmetry()) {
            return "Some steps can only move a symmetry, but there is none to move. A symmetry shared between several bodies belongs to the first of them.";
        }
    }
    return std::nullopt;
}

void BodySelectStrategy::set_mask_strategy(ParameterMaskStrategy&& strategy) {
    mask_strategy = std::move(strategy);
}
