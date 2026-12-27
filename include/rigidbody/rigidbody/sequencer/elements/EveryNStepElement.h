// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#pragma once

#include <rigidbody/sequencer/detail/InlineSignature.h>
#include <rigidbody/sequencer/detail/ParsedArgs.h>
#include <rigidbody/sequencer/elements/LoopElement.h>
#include <utility/observer_ptr.h>

namespace ausaxs::rigidbody::sequencer {
    class EveryNStepElement : public LoopElement {
        public:
            EveryNStepElement(observer_ptr<LoopElement> owner, int n);
            ~EveryNStepElement() override;

            void run() override;

            // the contents only run on every nth iteration of the surrounding loop
            int _count_optimization_steps(int multiplier, int depth) const override;
            void _check_steps(std::vector<detail::StepSettings>& settings, int depth) const override;

            static std::vector<std::string> _valid_arguments();
            static InlineSignature _valid_inline_arguments();
            static std::unique_ptr<GenericElement> _parse(observer_ptr<LoopElement> owner, ParsedArgs&& args);

        private:
            int n;
            int loop_counter = 0;
    };
}