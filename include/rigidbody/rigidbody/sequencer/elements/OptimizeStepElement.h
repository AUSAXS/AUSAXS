// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#pragma once

#include <rigidbody/sequencer/detail/InlineSignature.h>
#include <rigidbody/sequencer/detail/ParsedArgs.h>
#include <rigidbody/sequencer/elements/LoopElement.h>

namespace ausaxs::rigidbody::sequencer {
    class OnImprovementElement;

    /**
     * @brief An element that performs a single optimization step.
     *        This element has its own scope and can contain child elements that run after prepare_step() but before finish_step().
     */
    class OptimizeStepElement : public LoopElement {
        public:
            OptimizeStepElement(LoopElement* owner);
            ~OptimizeStepElement() override;

            void run() override;

            /**
             * @brief Check if the current step was accepted (improved).
             */
            bool was_accepted() const {return step_accepted;}

            // one step of its own, plus whatever its nested blocks perform
            int _count_optimization_steps(int multiplier, int depth) const override;
            void _check_steps(std::vector<detail::StepSettings>& settings, int depth) const override;

            static std::vector<std::string> _valid_arguments();
            static InlineSignature _valid_inline_arguments();
            static std::unique_ptr<GenericElement> _parse(observer_ptr<LoopElement> owner, ParsedArgs&& args);

        private:
            bool step_accepted = false;
    };
}