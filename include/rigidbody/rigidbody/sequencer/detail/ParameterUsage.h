// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#pragma once

#include <rigidbody/sequencer/SequencerFwd.h>
#include <utility/observer_ptr.h>

#include <unordered_map>

namespace ausaxs::rigidbody::sequencer::detail {
    /**
     * @brief The state of a dry run through a script, counting the optimization steps each "parameters" element is used for.
     */
    struct ParameterUsage {
        observer_ptr<const ParameterElement> active = nullptr;              // the element currently generating the parameters
        long long steps = 0;                                                // the steps it has generated since it was last run
        std::unordered_map<const EveryNStepElement*, int> every_counters;   // the number of times each "every" element has been reached
    };
}
