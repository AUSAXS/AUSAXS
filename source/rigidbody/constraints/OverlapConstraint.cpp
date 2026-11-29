// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#include <rigidbody/constraints/OverlapConstraint.h>

#include <data/Molecule.h>
#include <hist/scattering_model/DistanceHistogram.h>
#include <hist/scattering_model/IScatteringModel.h>
#include <utility/Console.h>
#include <utility/Logging.h>

using namespace ausaxs;
using namespace ausaxs::rigidbody::constraints;

OverlapConstraint::OverlapConstraint(observer_ptr<const data::Molecule> molecule) : molecule(molecule) {}

OverlapConstraint::~OverlapConstraint() {
    reset_statics();
}

void OverlapConstraint::reset_statics() {
    overlap_function = [] (double r) {return std::exp(-5*r);};
}

void OverlapConstraint::set_overlap_function(std::function<double(double)> func) {
    overlap_function = std::move(func);
}

double OverlapConstraint::evaluate() const {
    if (!initialized) [[unlikely]] {initialize();}
    if (target.empty()) [[unlikely]] {return 0;}
    auto current = molecule->get_total_histogram()->get_weighted_counts();
    double chi2 = 0;
    for (int i = 1; i < static_cast<int>(target.size()); i++) { // skip the self-correlation bin
        chi2 += std::pow((current[i] - target[i])*weights[i], 2);
    }
    return chi2;
}

double OverlapConstraint::weight(double r) {
    return overlap_function(r);
}

void OverlapConstraint::initialize() const {
    initialized = true;

    // define the target distribution from the same histogram evaluate() reads: the raw total of the manager. The composite model of
    // get_histogram() weights each pair by its form factors and the hydration scaling, so a target taken from it never matches the
    // current counts.
    auto hist = molecule->get_total_histogram();
    target = hist->get_weighted_counts();
    axis = hist->get_d_axis();
    weights.resize(axis.size());

    // calculate the weights and reduce their precision
    for (int i = 0; i < static_cast<int>(axis.size()); ++i) {
        weights[i] = weight(axis[i]);
        if (weights[i] < 1e-3) {weights[i] = 0;}
    }

    // find the last non-zero weight
    int i = static_cast<int>(axis.size())-1;
    for (; i > 0; i--) {
        if (weights[i] != 0) {break;}
    }

    // resize the histograms to the last non-zero weight
    target.resize(i);
    weights.resize(i);

    // the resolved distance range is an internal detail of the penalty function with no action attached to it, so it is logged rather than
    // printed; the bin-count warning below *is* actionable and stays on the console
    logging::log("Overlap constraint initialized. The distance range [0, " + std::to_string(axis[i]) + "]Å will be used for calculating the overlap penalty.");
    if (target.size() < 5) {console::print_warning("Warning: Only " + std::to_string(target.size()) + " bins will be used for calculating the overlap penalty. Consider decreasing the bin size in the histogram settings.");}
}