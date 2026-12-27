// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#include <rigidbody/sequencer/elements/ParameterElement.h>

#include <rigidbody/Rigidbody.h>
#include <rigidbody/parameters/ParameterGenerationFactory.h>
#include <rigidbody/parameters/decay/DecayFactory.h>
#include <rigidbody/parameters/decay/NoDecay.h>
#include <rigidbody/sequencer/Sequencer.h>
#include <rigidbody/sequencer/detail/ArgumentHelper.h>
#include <rigidbody/sequencer/detail/parse_error.h>
#include <rigidbody/sequencer/elements/LoopElement.h>

using namespace ausaxs;
using namespace ausaxs::rigidbody;
using namespace ausaxs::rigidbody::sequencer;

ParameterElement::ParameterElement(observer_ptr<LoopElement> owner, std::unique_ptr<parameter::ParameterGenerationStrategy> strategy) 
    : StructureRequiredGuard(owner), owner(owner), strategy(std::move(strategy)), line(owner->_get_sequencer()->_script_phase().parsing.line) {}

ParameterElement::~ParameterElement() = default;

void ParameterElement::run() {
    // the declaration is re-executed on every pass of an enclosing loop, and each pass starts a fresh decay schedule,
    // so that "iterations" always means the number of following optimisation steps this generator is valid for.
    strategy->get_decay_strategy()->reset();
    owner->_get_rigidbody()->parameter_generator = strategy;
}

void ParameterElement::_follow_parameters(detail::ParameterUsage& usage) const {
    _check_step_count(usage); // the previous parameters are used no further
    usage.active = this;
    usage.steps = 0;
}

void ParameterElement::_check_step_count(const detail::ParameterUsage& usage) {
    if (usage.active == nullptr) {return;}
    auto* decay = usage.active->strategy->get_decay_strategy();
    if (usage.steps <= decay->get_iterations() || dynamic_cast<parameter::decay::NoDecay*>(decay) != nullptr) {return;}
    throw except::parse_error("parameters", usage.active->line,
        "The amplitudes decay over " + std::to_string(decay->get_iterations()) + " \"iterations\", but the script uses them for " +
        std::to_string(usage.steps) + " optimization steps. Set \"iterations\" to at least " + std::to_string(usage.steps) + ", or use \"decay none\"."
    );
}

observer_ptr<parameter::ParameterGenerationStrategy> ParameterElement::get_parameter_strategy() const {
    return strategy.get();
}

namespace {
    enum class Args {iterations, translate, rotate, translate_axes, rotate_axes, sym_translate, sym_rotate, decay_strategy};
    std::unordered_map<Args, std::vector<std::string>> args_map = {
        {Args::iterations,      {"iterations"}},
        {Args::translate,       {"translate"}},
        {Args::rotate,          {"rotate"}},
        {Args::translate_axes,  {"translate_axes", "restrict"}},
        {Args::rotate_axes,     {"rotate_axes"}},
        {Args::sym_translate,   {"sym_translate"}},
        {Args::sym_rotate,      {"sym_rotate"}},
        {Args::decay_strategy,  {"decay"}}
    };

    // an axis selection is written as the axes it contains, e.g. "xy" or "z"
    parameter::Axes parse_axes(const std::string& name, const std::string& value) {
        parameter::Axes axes{.x = false, .y = false, .z = false};
        for (char c : value) {
            bool* axis = c == 'x' ? &axes.x : c == 'y' ? &axes.y : c == 'z' ? &axes.z : nullptr;
            if (axis == nullptr) {throw sequencer::except::parse_error("parameters", "Unknown axis \"" + std::string(1, c) + "\" in \"" + name + "\". Expected a combination of x, y, and z.");}
            if (*axis) {throw sequencer::except::parse_error("parameters", "Axis \"" + std::string(1, c) + "\" is named twice in \"" + name + "\".");}
            *axis = true;
        }
        if (value.empty()) {throw sequencer::except::parse_error("parameters", "\"" + name + "\" must name at least one axis.");}
        return axes;
    }
}

std::vector<std::string> ParameterElement::_valid_arguments() {
    static auto map = detail::get_arg_names<Args>(args_map);
    return map;
}

InlineSignature ParameterElement::_valid_inline_arguments() {
    return {.names = {}, .min = 0, .max = 0};
}

// parameters { iterations [n], and any of: translate, rotate, translate_axes, rotate_axes, sym_translate, sym_rotate, decay }
std::unique_ptr<GenericElement> ParameterElement::_parse(observer_ptr<LoopElement> owner, ParsedArgs&& args) { // NOLINT
    StructureRequiredGuard{owner};
    static auto get_decay_strategy = [] (std::string_view line) {
        if (line == "linear") {return settings::rigidbody::DecayStrategyChoice::Linear;}
        if (line == "exponential") {return settings::rigidbody::DecayStrategyChoice::Exponential;}
        if (line == "none") {return settings::rigidbody::DecayStrategyChoice::None;}
        throw except::parse_error("parameters", "Unknown choice \"" + std::string(line) + "\"");
    };

    auto iterations = args.get<int>(args_map[Args::iterations]);
    auto decay_strategy = args.get<std::string>(args_map[Args::decay_strategy], "linear");

    if (!iterations.found) {throw except::parse_error("parameters", "Missing required argument \"iterations\".");}
    if (iterations.value <= 0) {throw except::parse_error("parameters", "\"iterations\" must be positive, but got " + std::to_string(iterations.value) + ".");}

    // a component is optimised exactly when its amplitude is non-zero, so the amplitudes are the whole configuration
    parameter::ParameterAmplitudes amplitudes = {
        .translation = args.get<double>(args_map[Args::translate], 0).value,
        .rotation = args.get<double>(args_map[Args::rotate], 0).value,
        .symmetry_translation = args.get<double>(args_map[Args::sym_translate], 0).value,
        .symmetry_rotation = args.get<double>(args_map[Args::sym_rotate], 0).value
    };

    // an amplitude is a maximum step size: get_arg already refuses nan/inf, which would reach matrix::euler_angles as an assert
    for (double amplitude : {amplitudes.translation, amplitudes.rotation, amplitudes.symmetry_translation, amplitudes.symmetry_rotation}) {
        if (amplitude < 0) {throw except::parse_error("parameters", "Step amplitudes must be non-negative, but got " + std::to_string(amplitude) + ".");}
    }

    // the axes restrict the body moves to a subspace of the frame the structure was loaded in, e.g. "translate_axes xy" keeps
    // every unconstrained body centred in its initial xy-plane while it remains free to rotate
    auto translate_axes = args.get<std::string>(args_map[Args::translate_axes]);
    auto rotate_axes = args.get<std::string>(args_map[Args::rotate_axes]);
    if (translate_axes.found) {
        if (amplitudes.translation == 0) {throw except::parse_error("parameters", R"("translate_axes" requires a non-zero "translate".)");}
        amplitudes.translation_axes = parse_axes("translate_axes", translate_axes.value);
    }
    if (rotate_axes.found) {
        if (amplitudes.rotation == 0) {throw except::parse_error("parameters", R"("rotate_axes" requires a non-zero "rotate".)");}
        amplitudes.rotation_axes = parse_axes("rotate_axes", rotate_axes.value);
    }

    auto* rigidbody = owner->_get_rigidbody();
    bool has_symmetries = rigidbody->molecule.symmetry().has_symmetries();

    // nothing was named: fall back to optimising the symmetries, the only thing that can be done without an amplitude
    if (amplitudes.translation == 0 && amplitudes.rotation == 0 && amplitudes.symmetry_translation == 0 && amplitudes.symmetry_rotation == 0) {
        if (!has_symmetries) {
            throw except::parse_error("parameters", R"(Missing one of "translate", "rotate", "sym_translate", or "sym_rotate".)");
        }
        amplitudes.symmetry_translation = parameter::default_symmetry_translation(rigidbody);
        amplitudes.symmetry_rotation = parameter::default_symmetry_rotation();
    }

    if ((amplitudes.symmetry_translation != 0 || amplitudes.symmetry_rotation != 0) && !has_symmetries) {
        throw except::parse_error("parameters", "Symmetry optimisation was requested, but the molecule has no symmetries.");
    }

    return std::make_unique<ParameterElement>(
        owner,
        rigidbody::factory::create_parameter_strategy(
            rigidbody,
            rigidbody::factory::create_decay_strategy(iterations.value, get_decay_strategy(decay_strategy.value)),
            amplitudes
        )
    );
}
