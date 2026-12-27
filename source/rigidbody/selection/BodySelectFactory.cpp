// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#include <rigidbody/selection/BodySelectFactory.h>

#include <rigidbody/selection/ManualSelect.h>
#include <rigidbody/selection/ParameterMaskStrategy.h>
#include <rigidbody/selection/RandomBodySelect.h>
#include <rigidbody/selection/RandomConstraintSelect.h>
#include <rigidbody/selection/SequentialBodySelect.h>
#include <rigidbody/selection/SequentialConstraintSelect.h>
#include <settings/RigidBodySettings.h>

#include <cassert>
#include <utility>

using namespace ausaxs;
using namespace ausaxs::rigidbody::selection;

namespace {
    ParameterMaskStrategy create_mask_strategy(settings::rigidbody::ParameterMaskStrategyChoice choice) {
        using Choice = settings::rigidbody::ParameterMaskStrategyChoice;
        using Mask = ParameterMask;
        switch (choice) {
            case Choice::All:                   return {.masks={Mask::all()}};
            case Choice::Real:                  return {.masks={Mask::real_only()}};
            case Choice::Symmetry:              return {.masks={Mask::symmetry_only()}};
            case Choice::SymmetryTranslation:   return {.masks={Mask::symmetry_only_trans()}};
            case Choice::SymmetryAxis:          return {.masks={Mask::symmetry_only_axis()}};
            case Choice::Sequential:            return {.masks={Mask::real_only(), Mask::symmetry_only()}};
            case Choice::SequentialSymmetry:    return {.masks={Mask::symmetry_only_trans(), Mask::symmetry_only_axis()}};
            case Choice::SequentialReal:        return {.masks={Mask::real_only_rot(), Mask::real_only_trans()}};
            case Choice::Random:                return {.masks={Mask::symmetry_only(), Mask::real_only()}, .random=true};
            default:
                assert(false && "rigidbody::factory::create_mask_strategy: Unknown mask strategy. Did you forget to add it?");
                std::unreachable();
        }
    }
}

std::unique_ptr<BodySelectStrategy> rigidbody::factory::create_selection_strategy(observer_ptr<const Rigidbody> rigidbody, settings::rigidbody::BodySelectStrategyChoice choice) {
    return create_selection_strategy(rigidbody, choice, settings::rigidbody::ParameterMaskStrategyChoice::All);
}

std::unique_ptr<BodySelectStrategy> rigidbody::factory::create_selection_strategy(
    observer_ptr<const Rigidbody> rigidbody,
    settings::rigidbody::BodySelectStrategyChoice body_choice,
    settings::rigidbody::ParameterMaskStrategyChoice mask_choice)
{
    std::unique_ptr<BodySelectStrategy> strategy;
    switch (body_choice) {
        case settings::rigidbody::BodySelectStrategyChoice::RandomBodySelect:
            strategy = std::make_unique<RandomBodySelect>(rigidbody); break;
        case settings::rigidbody::BodySelectStrategyChoice::RandomConstraintSelect:
            strategy = std::make_unique<RandomConstraintSelect>(rigidbody); break;
        case settings::rigidbody::BodySelectStrategyChoice::SequentialBodySelect:
            strategy = std::make_unique<SequentialBodySelect>(rigidbody); break;
        case settings::rigidbody::BodySelectStrategyChoice::SequentialConstraintSelect:
            strategy = std::make_unique<SequentialConstraintSelect>(rigidbody); break;
        case settings::rigidbody::BodySelectStrategyChoice::ManualSelect:
            assert(false && "rigidbody::factory::create_selection_strategy: ManualSelect requires a target body; use create_manual_selection_strategy instead.");
            std::unreachable();
        default:
            assert(false && "rigidbody::factory::create_selection_strategy: Unknown strategy. Did you forget to add it to the switch statement?");
            std::unreachable();
    }
    strategy->set_mask_strategy(create_mask_strategy(mask_choice));
    return strategy;
}

std::unique_ptr<BodySelectStrategy> rigidbody::factory::create_manual_selection_strategy(observer_ptr<const Rigidbody> rigidbody, int ibody) {
    return create_manual_selection_strategy(rigidbody, ibody, settings::rigidbody::ParameterMaskStrategyChoice::All);
}

std::unique_ptr<BodySelectStrategy> rigidbody::factory::create_manual_selection_strategy(
    observer_ptr<const Rigidbody> rigidbody, int ibody, settings::rigidbody::ParameterMaskStrategyChoice mask_choice)
{
    auto strategy = std::make_unique<ManualSelect>(rigidbody, ibody);
    strategy->set_mask_strategy(create_mask_strategy(mask_choice));
    return strategy;
}

std::unique_ptr<BodySelectStrategy> rigidbody::factory::create_manual_symmetry_selection_strategy(
    observer_ptr<const Rigidbody> rigidbody, int ibody, int isymmetry)
{
    // the target names the slot; the mask only has to say that the pose stays frozen. BodySelectStrategy::next_mask carries the slot into the mask, so no
    // mask strategy needs to know about it.
    auto strategy = std::make_unique<ManualSelect>(rigidbody, ibody, isymmetry);
    strategy->set_mask_strategy(create_mask_strategy(settings::rigidbody::ParameterMaskStrategyChoice::Symmetry));
    return strategy;
}