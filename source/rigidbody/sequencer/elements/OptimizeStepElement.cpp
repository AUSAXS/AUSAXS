// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#include <rigidbody/sequencer/elements/OptimizeStepElement.h>

#include <rigidbody/Rigidbody.h>
#include <rigidbody/parameters/ParameterGenerationStrategy.h>
#include <rigidbody/selection/BodySelectStrategy.h>
#include <rigidbody/sequencer/Sequencer.h>
#include <rigidbody/sequencer/detail/parse_error.h>
#include <rigidbody/sequencer/elements/BodySelectElement.h>
#include <rigidbody/sequencer/elements/OnImprovementElement.h>
#include <rigidbody/sequencer/elements/ParameterElement.h>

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

void OptimizeStepElement::_check_steps(std::vector<detail::StepSettings>& settings, int depth) const {
    auto* rigidbody = _get_rigidbody();
    for (const auto& [select, parameters] : settings) {
        const auto& selector = select == nullptr ? *rigidbody->body_selector : *select->get_select_strategy();
        const auto& generator = parameters == nullptr ? *rigidbody->parameter_generator : *parameters->get_parameter_strategy();
        auto problem = selector.validate(generator.get_amplitudes());
        if (!problem.has_value()) {continue;}

        std::string source = parameters == nullptr ? "the default parameters" : "\"parameters\" at line " + std::to_string(parameters->_get_position().line);
        if (select == nullptr) {throw except::parse_error("optimize_step", _get_position().line, "With " + source + ": " + *problem);}
        throw except::parse_error("select", select->_get_position().line, "With " + source + ": " + *problem +
            " Leave out \"select\" to only make steps which can move something."
        );
    }
    _check_body_steps(settings, depth);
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