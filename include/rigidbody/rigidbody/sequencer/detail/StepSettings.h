// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#pragma once

#include <rigidbody/sequencer/SequencerFwd.h>
#include <utility/observer_ptr.h>

#include <compare>

namespace ausaxs::rigidbody::sequencer::detail {
    /**
     * @brief The elements deciding what an optimization step may move. A nullptr is the default used when the script has no such element.
     */
    struct StepSettings {
        observer_ptr<const BodySelectElement> select = nullptr;
        observer_ptr<const ParameterElement> parameters = nullptr;

        auto operator<=>(const StepSettings&) const = default;
    };
}
