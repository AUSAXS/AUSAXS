// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#include <mini/MinimumExplorer.h>

#include <mini/detail/FittedParameter.h>
#include <mini/detail/Parameter.h>
#include <utility/Exceptions.h>

#include <algorithm>
#include <cassert>

using namespace ausaxs;
using namespace ausaxs::mini;

MinimumExplorer::MinimumExplorer(residual_function func, int evals) : Minimizer(std::move(func)) {
    set_max_evals(evals);
}

MinimumExplorer::MinimumExplorer(residual_function func, const Parameter& param, int evals) : Minimizer(std::move(func)) {
    set_max_evals(evals);
    MinimumExplorer::add_parameter(param);
}

mini::Landscape MinimumExplorer::landscape(int evals) {
    assert(!parameters.empty() && "MinimumExplorer::landscape: No parameters were supplied.");
    if (!evaluations.evals.empty()) {return evaluations;} // if the minimizer has already been called, we can just reuse its result

    const Parameter& param = parameters[0];
    const auto& guess = param.guess;
    assert(guess.has_value() && "MinimumExplorer::landscape: The explored parameter must have a guess.");
    double xmid = *guess;
    double x = xmid;
    double fmin = function({xmid});

    // a step past the bounds ends the walk in that direction
    auto outside = [&param] (double x) {return param.bounds.has_value() && (x < param.bounds->min || param.bounds->max < x);};

    //###############################################################//
    //###        DETERMINE SPACING BETWEEN EVALUATIONS            ###//
    //###############################################################//
    // we want to find the smallest spacing that still changes the function value
    double spacing = 1e-5;
    int vchanges = 0;  // we want at least 2 changes for a decent estimate
    int counter = 0;   // counter to prevent infinite loop
    double factor = 2;          // step scaling factor
    record_evaluations(false);  // disable recording while determining spacing

    // reset the spacing
    auto reset_spacing = [&] () {
        spacing = 1e-5;
        if (const auto& bounds = param.bounds; bounds.has_value()) {
            spacing = std::min(spacing, (bounds->max - bounds->min)/evals);
        }
    };

    // update the spacing
    double fprev = fmin;
    auto update_spacing = [&] (double x) {
        double f = function({x});

        // check if the function value changed
        if (1e-6 < std::abs(f - fprev)) {
            vchanges++;
            if (2 < vchanges) {return true;} // stop after fval changed twice
            fprev = f;
            factor = 1.3;                    // scale slower since we're close to the final step size
        } else {
            spacing *= factor;
        }
        counter++;
        return false;
    };

    reset_spacing();
    while (counter < 20) { 
        x += spacing;                   // move to the right
        if (outside(x)) {counter = 20; break;}
        if (update_spacing(x)) {break;} // check if we have enough changes
        x = xmid;                       // move back to the middle
    }

    // if counter is 20 we couldn't determine the spacing by going to the right, so we try again but now going left
    if (counter == 20) {
        counter = 0;
        x = xmid;
        reset_spacing();
        while (counter < 20) {
            x -= spacing;                   // move to the left
            if (outside(x)) {counter = 20; break;}
            if (update_spacing(x)) {break;} // check if we have enough changes
            x = xmid;                       // move back to the middle
        }
    }

    // if counter is still 20 going left didn't work either. the function is probably ill-defined
    if (counter == 20) {
        throw except::bad_order("MinimumExplorer::landscape: Could not determine spacing for landscape.");
    }

    spacing /= 2; // step size is twice the distance between fval changes after ending the earlier loop


    //###############################################################//
    //###                 ESTIMATE MINIMUM VALUE                  ###//
    //###############################################################//
    record_evaluations(true); // start recording again

    // go three steps to the left
    x = xmid;               // go back to the middle
    fprev = fmin;           // keep track of last value
    counter = 0;            // reset counter
    int iter = 0;           // keep track of how many iterations we've done
    double start_space = spacing;
    for (int i = 0; i < 4; i++) {
        x -= spacing;
        if (outside(x)) {counter = 4; break;}
        double f = function({x});

        // check if the function value actually changed
        if (std::abs(fprev - f) < 1e-6) {
            // if not, refine the spacing and try again
            iter++;
            x += spacing;
            spacing *= 1.3;
            i--;
            evaluations.evals.pop_back();

            // if we've tried too many times going to the left doesn't work
            if (iter == 10) {
                spacing = start_space;
                counter = 4; // mark left side as being finished
                break;
            }
        }

        // check if this is a new minimum
        if (f < fmin) {
            fmin = f;
            continue;
        } 

        // check if this value is higher than the previous one
        if (fprev < f) {
            fprev = f;
            counter++;
        }
    }
    // if counter == 4 the function is monotonically increasing to the left, and we shouldn't explore it further
    bool left = !(counter == 4);

    // go three steps to the right
    x = xmid;       // go back to the middle
    fprev = fmin;   // reset fprev
    counter = 0;    // reset counter
    iter = 0;       // reset iter
    start_space = spacing;
    for (int i = 0; i < 4; i++) {
        x += spacing;
        if (outside(x)) {counter = 4; break;}
        double f = function({x});

        // check if the function value actually changed
        if (std::abs(fprev - f) < 1e-6) {
            // if not, refine the spacing and try again
            iter++;
            x -= spacing;
            spacing *= 1.3;
            i--;
            evaluations.evals.pop_back();

            // if we've tried too many times going to the right doesn't work
            if (iter == 10) {
                spacing = start_space;
                counter = 4; // mark right side as being finished
                break;
            }
        }

        // check if this is a new minimum
        if (f < fmin) {
            fmin = f;
            continue;
        }

        // check if this value is higher than the previous one
        if (fprev < f) {
            fprev = f;
            counter++;
        }
    }
    // if counter == 4 the function is monotonically increasing to the right, and we shouldn't explore it further
    bool right = !(counter == 4);

    // we now change tactics: instead of requiring 3 monotonic increases in fval before stopping, we now just want it to be higher than the mean four times in a row
    auto points = get_evaluated_points().as_dataset();
    double mu = points.mean(1);

    if (right) {
        // now go the remaining steps to the right, terminating if four consecutive evals are all above the mean
        counter = 0;
        x = xmid + 4*spacing;   // start four steps to the right of the middle
        int above = 0;          // number of consecutive points higher than the mean
        while (above < 4 && counter++ < (evals-9)/2) {
            x += spacing;
            if (outside(x)) {break;}
            double f = function({x});
            fmin = std::min(f, fmin);

            if (mu < f) {
                above++;
            } else {
                above = 0;
            }
        }
    }

    if (left) {
        // repeat for left-steps
        counter = 0;
        int above = 0;
        x = xmid - 4*spacing;   // start four steps to the left of the middle
        while (above < 4 && counter++ < (evals-9)/2) {
            x -= spacing;
            if (outside(x)) {break;}
            double f = function({x});
            fmin = std::min(f, fmin);

            if (mu < f) {
                above++;
            } else {
                above = 0;
            }
        }
    }

    return get_evaluated_points();
}

Result MinimumExplorer::minimize_override() {
    auto l = landscape(get_max_evals()).as_dataset();
    auto min = l.find_minimum(1);
    FittedParameter p(parameters[0], min[0], l.span(0) - min[0]);
    return {p, l.mean(1), fevals};
}

void MinimumExplorer::add_parameter(const Parameter& param) {
    assert(param.has_guess() && "MinimumExplorer::add_parameter: Guess value must be supplied.");
    assert(parameters.empty() && "MinimumExplorer::add_parameter: This minimizer only supports 1D problems.");
    parameters.push_back(param);
}