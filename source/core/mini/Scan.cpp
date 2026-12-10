// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#include <mini/Scan.h>

#include <mini/Golden.h>
#include <mini/detail/Parameter.h>

#include <cassert>

using namespace ausaxs;
using namespace ausaxs::mini;

Scan::Scan(residual_function func, int evals) : Minimizer(std::move(func)) {
    set_max_evals(evals);
}

Scan::Scan(residual_function func, const Parameter& param, int evals) : Minimizer(std::move(func)) {
    set_max_evals(evals);
    Scan::add_parameter(param);
}

mini::Landscape Scan::landscape(int evals) {
    // check if the minimizer has already been called
    if (!evaluations.evals.empty()) {
        // if so, we can just reuse its result
        return evaluations;
    }

    assert(parameters.size() == 1 && "Scan::landscape: Not implemented.");
    const auto& bounds_opt = parameters[0].bounds;
    assert(bounds_opt.has_value() && "Scan::landscape: The scanned parameter must be bounded.");
    const Limit& bounds = *bounds_opt;
    for (double val = bounds.min; val < bounds.max; val += bounds.span()/evals) {
        function({val});
    }
    return get_evaluated_points();
}

void Scan::add_parameter(const Parameter& param) {
    assert(param.has_bounds() && "Scan::add_parameter: The parameter must be supplied with limits for this minimizer.");
    assert(parameters.empty() && "Scan::add_parameter: This minimizer only supports 1D problems.");
    parameters.push_back(param);
}

Result Scan::minimize_override() {
    Dataset data = landscape(get_max_evals()).as_dataset();
    auto min = data.find_minimum(1);

    // find local minimum
    auto width = data.span(0).span()/data.size(); // find width of each step
    auto prev_bounds = parameters[0].bounds;
    assert(prev_bounds.has_value() && "Scan::minimize: The scanned parameter must be bounded.");
    parameters[0].bounds = Limit(std::max(min[0] - width, prev_bounds->min), std::min(min[0] + width, prev_bounds->max)); // update bounds
    parameters[0].guess = {}; // remove guess to avoid warning

    // record_evaluations(false);
    mini::Golden golden(get_recording_function(), parameters[0]);
    return golden.minimize();
}
