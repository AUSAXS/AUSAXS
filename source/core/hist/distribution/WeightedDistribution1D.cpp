// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#include <hist/distribution/WeightedDistribution1D.h>

#include <hist/distribution/Distribution1D.h>
#include <settings/HistogramSettings.h>

#include <algorithm>
#include <cassert>
#include <vector>

using namespace ausaxs;
using namespace ausaxs::hist;

WeightedDistribution1D::WeightedDistribution1D(const Distribution1D& other) : Container1D(other.size()) {
    for (int i = 0; i < other.size(); i++) {
        index(i).value = other.index(i);
    }
}

WeightedDistribution1D::WeightedDistribution1D(const std::vector<double>& bins) : WeightedDistribution1D(Distribution1D(bins)) {}

std::vector<double> WeightedDistribution1D::as_vector() const {
    return get_content();
}

std::vector<double> WeightedDistribution1D::get_content() const {
    std::vector<double> result(size());
    for (int i = 0; i < size(); i++) {
        result[i] = index(i).value;
    }
    return result;
}

double& WeightedDistribution1D::get_content(int i) {
    return index(i).value;
}

const double& WeightedDistribution1D::get_content(int i) const {
    return index(i).value;
}

std::vector<double> WeightedDistribution1D::get_weighted_axis() const {
    auto d_vals = Axis(0, size()*settings::axes::bin_width, size()).as_vector();
    const double half_width = settings::axes::bin_width/2;
    std::vector<double> weights(size());
    for (int i = 0; i < size(); i++) {
        // the weight-weighted mean distance; signed weights that nearly cancel can place it outside the bin, so keep it inside
        const auto& bin = index(i);
        weights[i] = bin.value == 0 ? d_vals[i] : std::clamp(bin.bin_center/bin.value, d_vals[i] - half_width, d_vals[i] + half_width);
    }
    return weights;
}

WeightedDistribution1D& WeightedDistribution1D::operator+=(const WeightedDistribution1D& rhs) {
    assert(this->size() == rhs.size());
    std::ranges::transform(*this, rhs, this->begin(), std::plus<>());
    return *this;
}

WeightedDistribution1D& WeightedDistribution1D::operator-=(const WeightedDistribution1D& rhs) {
    assert(this->size() == rhs.size());
    std::ranges::transform(*this, rhs, this->begin(), std::minus<>());
    return *this;
}