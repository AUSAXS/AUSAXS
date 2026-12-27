// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#pragma once

#include <rigidbody/RigidbodyFwd.h>
#include <rigidbody/parameters/ParameterAmplitudes.h>
#include <rigidbody/selection/ParameterMask.h>
#include <rigidbody/selection/ParameterMaskStrategy.h>
#include <rigidbody/selection/SymmetryTargets.h>
#include <utility/observer_ptr.h>

#include <cstddef>
#include <optional>
#include <string>
#include <vector>

namespace ausaxs::rigidbody::selection {
    /**
     * @brief This super-class defines the interface for the body selection strategies for the rigid-body optimization.
     * More specifically its implementations will decide in which order the bodies will be transformed by the optimization algorithm.
     */
    class BodySelectStrategy {
        public:
            BodySelectStrategy(observer_ptr<const Rigidbody> rigidbody);
            virtual ~BodySelectStrategy() = default;

            /**
             * @brief What a single optimization step acts on.
             */
            struct Target {
                int ibody = 0; //< the body to transform
                int iconstraint = -1;   //< index into the body's constraint list, or -1 to transform the body on its own
                int isymmetry = -1;     //< the body's symmetry slot to drive, or -1 to drive every one of them alike
            };

            struct SelectionResult {
                int ibody;
                int iconstraint;
                ParameterMask mask; //< carries the drawn symmetry slot in target_symmetry, if the target named one
            };

            /**
             * @brief Get the next target to be transformed.
             *
             * @param mask The parameter mask this step will run under. Implementations must return a target whose move space is non-empty under it: in
             *        particular, a symmetry-only mask requires a target naming a drivable symmetry slot (see symmetry_candidates).
             */
            virtual Target next(const ParameterMask& mask) = 0;

            /**
             * @brief Draw a parameter mask from the configured mask strategy, then a target compatible with it.
             *        Every step must have something to move, see validate().
             */
            SelectionResult next_mask();

            /**
             * @brief Check that every step has something to move under the given amplitudes.
             * @return A description of the problem, or nullopt if there is none.
             */
            std::optional<std::string> validate(const parameter::ParameterAmplitudes& amplitudes) const;

            /**
             * @brief Replace the mask strategy used by next_mask().
             */
            void set_mask_strategy(ParameterMaskStrategy&& strategy);

        protected:
            observer_ptr<const Rigidbody> rigidbody;

            /**
             * @brief The current number of bodies in the molecule.
             */
            int size_body() const;

            /**
             * @brief True if the mask leaves the body's rigid pose frozen, so only a symmetry slot can move under it.
             */
            static bool symmetry_only(const ParameterMask& mask);

            /**
             * @brief True if this strategy can find a symmetry to drive when the pose is frozen.
             */
            virtual bool can_drive_symmetry() const;

            /**
             * @brief Every symmetry slot the optimizer may drive. Non-owning views onto a shared symmetry are excluded, as driving them is a no-op.
             */
            const std::vector<SymmetryTargets::Slot>& symmetry_candidates() const;

            /**
             * @brief The slots of a single body the optimizer may drive, empty if it declares none.
             */
            const std::vector<int>& symmetry_candidates(int ibody) const;

            /**
             * @brief A uniformly drawn drivable symmetry slot, wrapped as a Target.
             */
            Target random_symmetry_target() const;

            /**
             * @brief The next drivable symmetry slot in pool order, advancing `cursor`.
             */
            Target next_symmetry_target(std::size_t& cursor) const;

            /**
             * @brief Pick the constraint index for a body. 
             *        Yields -1 if it has no constraints, the only one if it has exactly one, and a uniformly random one otherwise.
             */
            int random_constraint(int ibody) const;

        private:
            ParameterMaskStrategy mask_strategy;
    };
}
