// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#pragma once

#include <rigidbody/parameters/ParameterGenerationStrategy.h>
#include <rigidbody/parameters/decay/DecayStrategy.h>
#include <rigidbody/sequencer/SequencerFwd.h>
#include <rigidbody/sequencer/detail/InlineSignature.h>
#include <rigidbody/sequencer/detail/ParsedArgs.h>
#include <rigidbody/sequencer/elements/GenericElement.h>
#include <rigidbody/sequencer/elements/PhaseGuard.h>
#include <utility/observer_ptr.h>

#include <memory>

namespace ausaxs::rigidbody::sequencer {
    class ParameterElement : public GenericElement, public StructureRequiredGuard {
        public:
            ParameterElement(observer_ptr<LoopElement> owner, std::unique_ptr<rigidbody::parameter::ParameterGenerationStrategy> strategy);
            ~ParameterElement() override;

            void run() override;

            void _follow_parameters(detail::ParameterUsage& usage) const override;

            /**
             * @brief Throw a parse_error if the active parameters are used for more steps than their "iterations".
             */
            static void _check_step_count(const detail::ParameterUsage& usage);

            observer_ptr<rigidbody::parameter::ParameterGenerationStrategy> get_parameter_strategy() const;

            static std::vector<std::string> _valid_arguments();
            static InlineSignature _valid_inline_arguments();
            static std::unique_ptr<GenericElement> _parse(observer_ptr<LoopElement> owner, ParsedArgs&& args);

        private:
            observer_ptr<LoopElement> owner;
            std::shared_ptr<rigidbody::parameter::ParameterGenerationStrategy> strategy;
            int line; // where the element was declared in the script
    };
}