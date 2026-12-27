// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#pragma once

#include <rigidbody/sequencer/detail/StepSettings.h>

#include <vector>

namespace ausaxs::rigidbody::sequencer {
    class GenericElement {
        public:
            GenericElement() = default;
            virtual ~GenericElement() = default;

            virtual void run() = 0;

            /**
             * @brief The number of optimization steps this element performs when the loop holding it runs its body @a multiplier times.
             *        Only loop-like elements perform any. @a depth is the nesting depth, which guards against runaway recursion.
             */
            virtual int _count_optimization_steps(int /*multiplier*/, int /*depth*/) const {return 0;}

            /**
             * @brief Check that every optimization step this element performs has something to move.
             * @param settings All settings the script may have reached this element with. Updated to those it may leave it with.
             * @param depth The nesting depth, as for _count_optimization_steps.
             * @throws except::parse_error if a step has nothing to move.
             */
            virtual void _check_steps(std::vector<detail::StepSettings>& /*settings*/, int /*depth*/) const {}
    };
}