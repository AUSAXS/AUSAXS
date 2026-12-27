// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#include <rigidbody/sequencer/detail/SequenceParser.h>

#include <io/ExistingFile.h>
#include <rigidbody/sequencer/detail/AdditionalElements.h>
#include <rigidbody/sequencer/detail/ParsedArgs.h>
#include <rigidbody/sequencer/detail/ValidElements.h>
#include <rigidbody/sequencer/detail/parse_error.h>
#include <rigidbody/sequencer/elements/All.h>
#include <utility/Exceptions.h>
#include <utility/Logging.h>
#include <utility/StringUtils.h>
#include <utility/observer_ptr.h>

#include <fstream>
#include <sstream>
#include <tuple>
#include <unordered_map>

using namespace ausaxs;
using namespace ausaxs::rigidbody::sequencer;
using namespace ausaxs::rigidbody::sequencer::detail;

using ausaxs::except::io_error;
using ausaxs::rigidbody::sequencer::except::parse_error;

namespace {
    // tokenize a line respecting quoted strings; '#' outside quotes starts a comment and discards the rest
    std::vector<std::string> tokenize(std::string_view s) {
        return utility::split_quoted(s, " \t\r,;", '#');
    }

    bool is_opening_brace(char c) {return c == '{' || c == '[' || c == '(';}
    bool is_closing_brace(char c) {return c == '}' || c == ']' || c == ')';}

    // check if the last token is a standalone opening/closing brace (not a value that happens to end with one)
    bool ends_with_opening_brace(const std::vector<std::string>& tokens) {
        if (tokens.empty()) {return false;}
        const auto& t = tokens.back();
        return t.size() == 1 && is_opening_brace(t[0]);
    }

    bool ends_with_closing_brace(const std::vector<std::string>& tokens) {
        if (tokens.empty()) {return false;}
        const auto& t = tokens.back();
        return t.size() == 1 && is_closing_brace(t[0]);
    }
}

std::unique_ptr<Sequencer> SequenceParser::parse_text(const std::string& script) {
    std::istringstream in(script);
    return parse(in);
}

std::unique_ptr<Sequencer> SequenceParser::parse_file(const io::ExistingFile& config) {
    std::ifstream in(config.path());
    if (!in.is_open()) {throw ausaxs::except::io_error("SequenceParser::parse: Could not open file \"" + config.path() + "\".");}
    return parse(in, config.directory());
}

std::unique_ptr<Sequencer> SequenceParser::parse(std::istream& in, const std::string& config_folder) {
    std::unique_ptr<Sequencer> sequencer = std::make_unique<Sequencer>(); // the main sequencer object

    // the top element of this stack is the current loop element which new elements will be added to
    // note that the sequencer itself is just a dummy loop element with an iteration count of 1
    loop_stack = {sequencer.get()};
    sequencer->_set_config_folder(config_folder);

    logging::log("Parsed script:");
    std::string line;
    int line_no = 0;
    while(!in.eof()) {
        std::getline(in, line);
        ++line_no;
        if (line.empty()) {continue;}
        const int element_line = line_no; // line_no moves on past a multiline argument block

        ParsedArgs pargs;
        auto tokens = tokenize(line);
        if (tokens.empty()) {continue;}

        if (ends_with_opening_brace(tokens)) { // if the last token ends with an opening brace, read a multiline arg block
            // anything between the element name and the brace is an inline argument; capture it so that combining the two
            // forms is rejected below instead of being silently discarded
            if (2 < tokens.size()) {
                pargs.inlined.line_number = line_no;
                pargs.inlined.values = std::vector<std::string>(tokens.begin()+1, tokens.end()-1);
            }

            std::string argline;
            std::getline(in, argline);
            ++line_no;
            auto sub_tokens = tokenize(argline);
            while (!ends_with_closing_brace(sub_tokens)) {
                if (sub_tokens.size() == 1) {
                    throw ausaxs::except::runtime_error("SequenceParser::parse: Missing value for key \"" + sub_tokens[0] + "\" in line " + std::to_string(line_no) + ".");
                }
                if (!sub_tokens.empty()) {
                    ParsedArgs::Args sub_args;
                    sub_args.line_number = line_no;
                    for (size_t i = 1; i < sub_tokens.size(); ++i) {
                        sub_args.args.push_back({line_no, sub_tokens[i]});
                    }
                    pargs.named[sub_tokens[0]] = std::move(sub_args);
                }

                if (in.eof()) { throw io_error("SequenceParser::parse: Unescaped argument list starting in line \"" + line + "\"."); }
                std::getline(in, argline);
                ++line_no;
                sub_tokens = tokenize(argline);
            }
        }

        // else: all remaining inline tokens are positional anonymous arguments
        else if (tokens.size() >= 2) {
            pargs.inlined.line_number = line_no;
            pargs.inlined.values = std::vector<std::string>(tokens.begin()+1, tokens.end());
        }

        // log each element as it was understood
        std::string parsed_element = tokens[0];
        if (!pargs.named.empty() || !pargs.inlined.empty()) {
            parsed_element += " {\n";
            for (const auto& [key, value] : pargs.named) {
                parsed_element += "\t" + key + ": ";
                for (const auto& v : value.args) {parsed_element += "\"" + v.str + "\" ";}
                parsed_element += "\n";
            }
            if (!pargs.inlined.empty()) {
                parsed_element += "\tinline: ";
                for (const auto& v : pargs.inlined.values) {parsed_element += "\"" + v + "\" ";}
                parsed_element += "\n";
            }
            parsed_element += "}";
        }
        logging::log(parsed_element);

        auto& elements = loop_stack.back()->_get_elements();
        auto type = get_type(tokens[0], element_line);

        // validate the argument forms and counts for this element type
        validate_argument_forms(tokens[0], pargs);         // ensure inline and named args are not mixed
        validate_named_arguments(type, tokens[0], pargs);  // ensure all named args are valid
        validate_inline_arguments(type, tokens[0], pargs); // ensure the inline arg count is valid

        // dispatch maps for the common cases
        using ElementParser = std::unique_ptr<GenericElement>(*)(observer_ptr<LoopElement>, ParsedArgs&&);
        using VoidParser = void(*)(observer_ptr<LoopElement>, ParsedArgs&&);
        static const std::unordered_map<ElementType, ElementParser> element_parsers = {
            {ElementType::AutomaticConstraint, AutoConstraintsElement::_parse},
            {ElementType::BodySelect,          BodySelectElement::_parse},
            {ElementType::ConvertToSymmetry,   ConvertToSymmetryElement::_parse},
            {ElementType::Copy,                CopyBodyElement::_parse},
            {ElementType::DebugCounter,        DebugCounterElement::_parse},
            {ElementType::Delete,              DeleteElement::_parse},
            {ElementType::EveryNStep,          EveryNStepElement::_parse},
            {ElementType::LoadElement,         LoadElement::_parse},
            {ElementType::LoopBegin,           LoopElement::_parse},
            {ElementType::Merge,               MergeElement::_parse},
            {ElementType::Message,             MessageElement::_parse},
            {ElementType::OnImprovement,       OnImprovementElement::_parse},
            {ElementType::OptimizeStep,        OptimizeStepElement::_parse},
            {ElementType::OutputFolder,        OutputFolderElement::_parse},
            {ElementType::Parameter,           ParameterElement::_parse},
            {ElementType::RelativeHydration,   RelativeHydrationElement::_parse},
            {ElementType::Rename,              RenameElement::_parse},
            {ElementType::Save,                SaveElement::_parse},
            {ElementType::Settings,            SettingsElement::_parse},
            {ElementType::Split,               SplitElement::_parse},
            {ElementType::SymmetryElement,     SymmetryElement::_parse},
            {ElementType::Transform,           TransformElement::_parse},
            {ElementType::Update,              UpdateElement::_parse},
            {ElementType::Log,                 detail::LogElement::_parse},
        };
        static const std::unordered_map<ElementType, VoidParser> void_parsers = {
            {ElementType::Constraint,          ConstraintElement::_parse},
            {ElementType::LoopEnd,             detail::LoopEndElement::_parse},
            {ElementType::OverlapStrength,     detail::OverlapStrengthElement::_parse},
            {ElementType::Seed,                detail::SeedElement::_parse},
        };

        sequencer->_script_phase().parsing = {.element = tokens[0], .line = element_line}; // lets the phase guards say where an element is out of place
        if (element_parsers.contains(type)) {elements.emplace_back(element_parsers.at(type)(loop_stack.back(), std::move(pargs)));}
        else if (void_parsers.contains(type)) {void_parsers.at(type)(loop_stack.back(), std::move(pargs));}
        switch (type) { // additional work for elements that require it
            case ElementType::LoopBegin:
                // the returned element _may_ be a CopyLoopElement which does not open a new scope
                if (auto* loop = dynamic_cast<LoopElement*>(elements.back().get())) {loop_stack.emplace_back(loop);}
                break;

            case ElementType::LoopEnd:
                if (loop_stack.size() == 1) {throw except::parse_error("end", "Too many \"end\" statements.");}
                loop_stack.pop_back();
                break;

            case ElementType::OptimizeStep:
            case ElementType::EveryNStep:
            case ElementType::OnImprovement:
                loop_stack.emplace_back(static_cast<LoopElement*>(elements.back().get()));
                break;

            default:
                break;
        }
    }
    if (loop_stack.size() != 1) {throw parse_error("base", "Missing \"end\" statement.");}

    // elements which only use the structure when they run may come before the "load", but there must be one
    if (sequencer->_script_phase().current == Phase::Empty) {throw parse_error("base", "The script does not load a structure. Add a \"load\" element.");}

    // no parameters may be used for more steps than they were declared for, as their amplitudes are not defined past that
    std::ignore = sequencer->_count_optimization_steps(1, 0); // throws if a loop copies itself, which would never end below
    ParameterUsage usage;
    sequencer->_follow_parameters(usage);
    ParameterElement::_check_step_count(usage);
    return sequencer;
}