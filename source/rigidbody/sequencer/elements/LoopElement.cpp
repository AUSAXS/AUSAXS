// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#include <rigidbody/sequencer/elements/LoopElement.h>

#include <rigidbody/Rigidbody.h>
#include <rigidbody/detail/MoleculeTransformParametersAbsolute.h>
#include <rigidbody/detail/SystemSpecification.h>
#include <rigidbody/sequencer/Sequencer.h>
#include <rigidbody/sequencer/detail/parse_error.h>
#include <rigidbody/sequencer/elements/CopyLoopElement.h>
#include <rigidbody/sequencer/elements/ParameterElement.h>
#include <utility/StringUtils.h>

#include <algorithm>
#include <cassert>
#include <ranges>

using namespace ausaxs;
using namespace ausaxs::rigidbody::sequencer;

namespace {
    std::unordered_map<std::string, observer_ptr<LoopElement>> loop_names;
    observer_ptr<LoopElement> last_loop_element = nullptr;
}

LoopElement::LoopElement(observer_ptr<LoopElement> owner, int repeats) : RunPhaseGuard(owner), iterations(repeats), owner(owner) {}

void LoopElement::_reset_counters() {
    total_loop_count = 0;
    global_counter = 0;
}

void LoopElement::_reset_named_loops() {
    loop_names.clear();
    last_loop_element = nullptr;
}

LoopElement::~LoopElement() {
    _reset_counters();
    _reset_named_loops();
}

std::shared_ptr<fitter::FitResult> LoopElement::execute() {
    return owner->execute(); // propagate upwards to the main Sequencer
}

void LoopElement::run() {
    for (int i = 0; i < iterations; ++i) {
        // checked here rather than between the individual elements so a stopped iteration is never left half-finished
        if (_stop_requested()) {return;}
        for (auto& element : elements) {
            element->run();
        }
    }
}

observer_ptr<rigidbody::Rigidbody> LoopElement::_get_rigidbody() const {
    assert(owner != nullptr && "LoopElement::_get_rigidbody: Owner is null.");
    return owner->_get_rigidbody();
}

observer_ptr<data::Molecule> LoopElement::_get_molecule() const {
    assert(owner != nullptr && "LoopElement::_get_molecule: Owner is null.");
    return owner->_get_molecule();
}

observer_ptr<rigidbody::detail::MoleculeTransformParametersAbsolute> LoopElement::_get_best_conf() const {
    assert(owner != nullptr && "LoopElement::_get_best_conf: Owner is null.");
    return owner->_get_best_conf();
}

observer_ptr<rigidbody::detail::MoleculeTransformParametersAbsolute> LoopElement::_get_current_conf() const {
    return &_get_rigidbody()->conformation->absolute_parameters;
}

observer_ptr<LoopElement> LoopElement::_get_owner() const {
    assert(owner != nullptr && "LoopElement::_get_owner: Owner is null.");
    return owner;
}

observer_ptr<const Sequencer> LoopElement::_get_sequencer() const {
    assert(owner != nullptr && "LoopElement::_get_sequencer: Owner is null.");
    return owner->_get_sequencer();
}

observer_ptr<Sequencer> LoopElement::_get_sequencer() {
    assert(owner != nullptr && "LoopElement::_get_sequencer: Owner is null.");
    return owner->_get_sequencer();
}

std::vector<std::unique_ptr<GenericElement>>& LoopElement::_get_elements() {
    return elements;
}

int LoopElement::_get_loop_iterations() const {
    return iterations;
}

void LoopElement::_request_stop() {
    stop_flag.store(true, std::memory_order_relaxed);
}

bool LoopElement::_stop_requested() {
    return stop_flag.load(std::memory_order_relaxed);
}

void LoopElement::_clear_stop_request() {
    stop_flag.store(false, std::memory_order_relaxed);
}

int LoopElement::_get_current_iteration() {
    return global_counter;
}

int LoopElement::_get_total_iterations() {
    return total_loop_count;
}

// Nested loops multiply the counter by their own iteration count as they are entered, so a step deep in the tree is
// counted once for every time it is reached.
int LoopElement::_count_body_steps(int multiplier, int depth) const {
    if (100 < ++depth) {throw ausaxs::except::runtime_error("LoopElement::_count_body_steps: element tree too deep");}
    int steps = 0;
    for (const auto& e : elements) {steps += e->_count_optimization_steps(multiplier, depth);}
    return steps;
}

int LoopElement::_count_optimization_steps(int multiplier, int depth) const {
    return _count_body_steps(multiplier*iterations, depth);
}

void LoopElement::_check_body_steps(std::vector<detail::StepSettings>& settings, int depth) const {
    if (100 < ++depth) {throw ausaxs::except::runtime_error("LoopElement::_check_body_steps: element tree too deep");}
    for (const auto& e : elements) {e->_check_steps(settings, depth);}
}

void LoopElement::_check_conditional_body_steps(std::vector<detail::StepSettings>& settings, int depth) const {
    auto skipped = settings;
    _check_body_steps(settings, depth);
    settings.insert(settings.end(), skipped.begin(), skipped.end());
    std::ranges::sort(settings);
    auto duplicates = std::ranges::unique(settings);
    settings.erase(duplicates.begin(), duplicates.end());
}

void LoopElement::_check_steps(std::vector<detail::StepSettings>& settings, int depth) const {
    // settings made late in the body apply to the steps before them on the next pass. With two settings, which may each be made in a conditional
    // block, two passes reach every combination, and the third checks the steps with all of them
    for (int i = 0; i < std::min(iterations, 3); ++i) {_check_body_steps(settings, depth);}
}

void LoopElement::_recount_total_iterations(observer_ptr<LoopElement> root) {
    total_loop_count = root->_count_optimization_steps(1, 0);
}

std::vector<std::string> LoopElement::_valid_arguments() {
    return {};
}

InlineSignature LoopElement::_valid_inline_arguments() {
    return {.names = {"name", "iterations"}, .min = 0, .max = 2};
}

std::unique_ptr<GenericElement> LoopElement::_parse(observer_ptr<LoopElement> owner, ParsedArgs&& args) { // NOLINT
    RunPhaseGuard{owner}; // checked up front, as the patterns below would otherwise catch a phase error and try the next pattern
    auto deduce_iteration_count = [&]() -> int {
        // find the last parameter element by traversing backwards and upwards through the owner chain
        auto find_last_parameter_element = [&]() -> observer_ptr<ParameterElement> {
            observer_ptr<LoopElement> current = owner;
            int escape_counter = 0;
            while (current != nullptr) {
                // the loop being parsed is not added to its owner yet, so the last match in a scope is the nearest preceding one
                for (auto& e : std::views::reverse(current->_get_elements())) {
                    if (auto* parameter_element = dynamic_cast<ParameterElement*>(e.get())) {
                        return parameter_element;
                    }
                }
                // the Sequencer is the top of the chain and has no owner to continue to, so the search ends here
                if (dynamic_cast<Sequencer*>(current) != nullptr) {break;}
                current = current->_get_owner();
                if (100 < ++escape_counter) {throw ausaxs::except::runtime_error("LoopElement::_parse::create: owner chain too long while searching for last parameter element.");}
            }
            return nullptr;
        };

        auto* last_parameter_element = find_last_parameter_element();
        if (!last_parameter_element) {
            throw except::parse_error("loop", 
                "Could not deduce the number of iterations: no preceding \"parameters\" element was found. "
                "Either add one, or state the count explicitly as e.g. \"loop 100\"."
            );
        }
        int iterations = last_parameter_element->get_parameter_strategy()->get_decay_strategy()->get_iterations();
        return iterations;
    };

    if (args.inlined.empty()) { // pattern 1: [] - iteration count deduced from the last parameter element
        return std::make_unique<LoopElement>(owner, deduce_iteration_count());
    }

    // an iteration count must be a positive integer; parsed strictly, since std::stoi read "1e3" as 1 and "-3" as zero steps
    auto parse_count = [&] (const std::string& token) {
        if (!utility::isinteger(token)) {throw except::parse_error("loop", args.inlined, "\"" + token + "\" is not a valid number of iterations; expected a positive integer.");}
        int iterations = search::parse_int(token);
        if (iterations <= 0) {throw except::parse_error("loop", args.inlined, "The number of iterations must be positive, but got " + token + ".");}
        return iterations;
    };

    // a token that starts like a number is always meant as a count, never as a loop name
    auto looks_numeric = [] (std::string_view token) {
        return !token.empty() && (utility::isdigit(token[0]) || token[0] == '-' || token[0] == '+' || token[0] == '.');
    };

    if (args.inlined.size() == 1) {
        const auto& name = args.inlined[0];

        // pattern 2: [iterations]
        if (looks_numeric(name)) {return std::make_unique<LoopElement>(owner, parse_count(name));}

        // pattern 3: [duplicate|copy] - repeats the most recently named loop
        if (name == "duplicate" || name == "copy") {
            if (loop_names.empty()) {throw except::parse_error("loop", args.inlined, "No previous loop found to duplicate.");}
            return std::make_unique<CopyLoopElement>(owner, last_loop_element);
        }

        // pattern 4: [name] - iteration count deduced as in pattern 1
        if (loop_names.contains(name)) {throw except::parse_error("loop", args.inlined, "Loop name \"" + name + "\" already exists.");}
        auto loop = std::make_unique<LoopElement>(owner, deduce_iteration_count());
        loop_names[name] = loop.get();
        last_loop_element = loop.get();
        return loop;
    }

    // pattern 5: [duplicate|copy] [name] - repeats the named loop
    if (args.inlined[0] == "duplicate" || args.inlined[0] == "copy") {
        const auto& name = args.inlined[1];
        if (!loop_names.contains(name)) {throw except::parse_error("loop", args.inlined, "Target loop name \"" + name + "\" does not exist.");}
        return std::make_unique<CopyLoopElement>(owner, loop_names.at(name));
    }

    // pattern 6: [name] [iterations]
    int iterations = parse_count(args.inlined[1]);
    const auto& name = args.inlined[0];
    if (loop_names.contains(name)) {throw except::parse_error("loop", args.inlined, "Loop name \"" + name + "\" already exists.");}
    auto loop = std::make_unique<LoopElement>(owner, iterations);
    loop_names[name] = loop.get();
    last_loop_element = loop.get();
    return loop;
}