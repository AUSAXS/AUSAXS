// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#pragma once

#include <rigidbody/sequencer/detail/ParameterUsage.h>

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
             * @brief Mirror run() without doing any work, only following which parameters each optimization step uses.
             */
            virtual void _follow_parameters(detail::ParameterUsage& /*usage*/) const {}
    };
}