// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#pragma once

#include <rigidbody/selection/BodySelectStrategy.h>
#include <rigidbody/sequencer/SequencerFwd.h>
#include <rigidbody/sequencer/detail/InlineSignature.h>
#include <rigidbody/sequencer/detail/ParsedArgs.h>
#include <rigidbody/sequencer/elements/GenericElement.h>
#include <rigidbody/sequencer/elements/PhaseGuard.h>
#include <utility/observer_ptr.h>

#include <memory>

namespace ausaxs::rigidbody::sequencer {
    class BodySelectElement : public GenericElement, public StructureRequiredGuard {
        public:
            BodySelectElement(observer_ptr<LoopElement> owner, std::unique_ptr<rigidbody::selection::BodySelectStrategy> strategy);
            ~BodySelectElement() override;

            void run() override;

            void _check_steps(std::vector<detail::StepSettings>& settings, int depth) const override;

            observer_ptr<const rigidbody::selection::BodySelectStrategy> get_select_strategy() const;

            static std::vector<std::string> _valid_arguments();
            static InlineSignature _valid_inline_arguments();
            static std::unique_ptr<GenericElement> _parse(observer_ptr<LoopElement> owner, ParsedArgs&& args);

        private:
            observer_ptr<LoopElement> owner;
            std::shared_ptr<rigidbody::selection::BodySelectStrategy> strategy;
    };
}