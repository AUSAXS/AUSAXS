// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#include <rigidbody/sequencer/elements/OptimizeStepElement.h>

#include <rigidbody/sequencer/Sequencer.h>
#include <rigidbody/sequencer/elements/OnImprovementElement.h>

using namespace ausaxs::rigidbody::sequencer;
OptimizeStepElement::OptimizeStepElement(observer_ptr<LoopElement> owner) : LoopElement(owner, 1) {}

OptimizeStepElement::~OptimizeStepElement() = default;

void OptimizeStepElement::run() {
    ++global_counter; // an optimization step is the unit the iteration counters are expressed in
    step_accepted = _get_sequencer()->_get_controller()->prepare_step();

    // Run all child elements after prepare_step() but before finish_step()
    // This allows them to see the attempted transformation
    for (auto& e : elements) {
        e->run();
    }

    _get_sequencer()->_get_controller()->finish_step();
}

int OptimizeStepElement::_count_optimization_steps(int multiplier, int depth) const {
    return multiplier + _count_body_steps(multiplier*iterations, depth);
}

void OptimizeStepElement::_follow_parameters(detail::ParameterUsage& usage) const {
    ++usage.steps; // the step is generated before the contents are run
    LoopElement::_follow_parameters(usage);
}

std::vector<std::string> OptimizeStepElement::_valid_arguments() {
    return {};
}

InlineSignature OptimizeStepElement::_valid_inline_arguments() {
    return {.names = {}, .min = 0, .max = 0};
}

// optimize_step - opens a block run after each optimization step
std::unique_ptr<GenericElement> OptimizeStepElement::_parse(observer_ptr<LoopElement> owner, ParsedArgs&& /*unused*/) {
    return std::make_unique<OptimizeStepElement>(owner);
}