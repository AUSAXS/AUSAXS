// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#pragma once

#include <rigidbody/sequencer/detail/InlineSignature.h>
#include <rigidbody/sequencer/detail/ParsedArgs.h>
#include <rigidbody/sequencer/elements/LoopElement.h>
#include <utility/observer_ptr.h>

namespace ausaxs::rigidbody::sequencer {
    class OptimizeStepElement;

    /**
     * @brief A conditional element that runs its children only if the optimization step was accepted.
     *        This must be a child of OptimizeStepElement.
     */
    class OnImprovementElement : public LoopElement {
        public:
            OnImprovementElement(observer_ptr<OptimizeStepElement> owner);
            ~OnImprovementElement() override;

            void run() override;

            // whether the contents run is only known at runtime, so they are left out
            void _follow_parameters(detail::ParameterUsage& /*usage*/) const override {}

            static std::vector<std::string> _valid_arguments();
            static InlineSignature _valid_inline_arguments();
            static std::unique_ptr<GenericElement> _parse(observer_ptr<LoopElement> owner, ParsedArgs&& args);

        private:
            observer_ptr<OptimizeStepElement> owner;
    };
}