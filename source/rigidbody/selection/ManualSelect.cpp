// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#include <rigidbody/selection/ManualSelect.h>

#include <rigidbody/Rigidbody.h>
#include <rigidbody/selection/SymmetryTargets.h>
#include <utility/Exceptions.h>

using namespace ausaxs::rigidbody::selection;

ManualSelect::ManualSelect(observer_ptr<const Rigidbody> rigidbody, int ibody, std::unique_ptr<ParameterMaskStrategy> mask_strategy)
    : BodySelectStrategy(rigidbody, std::move(mask_strategy)), ibody(ibody)
{
    // selecting the body itself moves all of its symmetries together, which is harmless for the undrivable views among them as long as at least one
    // slot can move. If none can, a step freezing the pose would perturb nothing at all
    if (has_symmetry_only_steps() && symmetry_candidates(ibody).empty()) {
        throw except::invalid_argument(
            "ManualSelect::ManualSelect: The selected parameter mask optimizes only the symmetries in some steps, but body " + std::to_string(ibody) + " "
            "declares none that can be driven. Note that a symmetry shared between several bodies is only drivable through the body owning it."
        );
    }
}

// the target names the slot, so the mask only has to say that the pose stays frozen. next_mask carries the slot into the mask
ManualSelect::ManualSelect(observer_ptr<const Rigidbody> rigidbody, int ibody, int isymmetry)
    : BodySelectStrategy(rigidbody, std::make_unique<SymmetryOnlyMaskStrategy>())
{
    // a body participating in a shared symmetry declares it as a view onto the owner's copy. Naming that slot means the shared symmetry, so follow the link
    // rather than refusing the only name the user has for this body. Anything genuinely undrivable is rejected here, before the optimizer spends its whole
    // budget on a move that cannot change anything.
    auto target = rigidbody->symmetry_targets->resolve(ibody, isymmetry);
    if (!target.has_value()) {
        throw except::invalid_argument(
            "ManualSelect::ManualSelect: Symmetry " + std::to_string(isymmetry) + " of body " + std::to_string(ibody) + " cannot be optimized."
        );
    }
    this->ibody = target->ibody;
    this->isymmetry = target->isymmetry;
}

ManualSelect::~ManualSelect() = default;

BodySelectStrategy::Target ManualSelect::next(const ParameterMask&) {
    if (0 <= isymmetry) {return {.ibody=ibody, .iconstraint=-1, .isymmetry=isymmetry};}

    // selecting the body itself leaves target_symmetry unset, so all of its symmetries move together, which is what "optimize this body" should mean
    return {.ibody=ibody, .iconstraint=random_constraint(ibody), .isymmetry=-1};
}
