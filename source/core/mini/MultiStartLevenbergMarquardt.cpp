// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#include <mini/MultiStartLevenbergMarquardt.h>
#include <mini/LevenbergMarquardt.h>
#include <mini/detail/Parameter.h>

#include <algorithm>
#include <cassert>
#include <optional>
#include <ranges>

using namespace ausaxs;
using namespace ausaxs::mini;

MultiStartLevenbergMarquardt::MultiStartLevenbergMarquardt(residual_function func, const std::vector<Parameter>& params) : Minimizer(std::move(func)) {
    for (const auto& p : params) {add_parameter(p);}
}

Result MultiStartLevenbergMarquardt::minimize_override() {
    const int n = static_cast<int>(parameters.size());

    // a single local run from the given start
    auto local = [this] (const std::vector<double>& x0) {
        std::vector<Parameter> params = parameters;
        for (int j = 0; j < static_cast<int>(params.size()); ++j) {params[j].guess = x0[j];}
        LevenbergMarquardt lm(get_recording_function(), params);
        return lm.minimize();
    };

    std::vector<std::vector<double>> starts_list;
    if (std::ranges::all_of(parameters, [] (const Parameter& p) {return p.guess.has_value();})) {
        std::vector<double> guess(n);
        for (int j = 0; j < n; ++j) {guess[j] = *parameters[j].guess;}
        starts_list.push_back(std::move(guess));
    }

    if (std::ranges::all_of(parameters, [] (const Parameter& p) {return p.bounds.has_value();})) {
        // the grid includes the bounds, where minima often lie
        assert(2 <= grid_points && "MultiStartLevenbergMarquardt::minimize_override: grid_points must be at least 2.");
        const int k = grid_points;
        int N = 1;
        for (int j = 0; j < n; ++j) {N *= k;}

        std::vector<double> F(N);
        std::vector<std::vector<double>> X(N, std::vector<double>(n));
        for (int i = 0; i < N; ++i) {
            for (int j = 0, t = i; j < n; ++j, t /= k) {
                const auto& b = *parameters[j].bounds;
                X[i][j] = b.min + (t%k)*(b.max - b.min)/(k-1);
            }
            F[i] = function(X[i]);
        }

        // grid points no higher than any of their 2n neighbours
        std::vector<int> minima;
        for (int i = 0; i < N; ++i) {
            bool is_min = true;
            for (int j = 0, t = i, stride = 1; j < n && is_min; ++j, t /= k, stride *= k) {
                int c = t%k;
                if (0 < c   && F[i-stride] < F[i]) {is_min = false;}
                if (c < k-1 && F[i+stride] < F[i]) {is_min = false;}
            }
            if (is_min) {minima.push_back(i);}
        }
        std::ranges::sort(minima, {}, [&F] (int i) {return F[i];});
        if (max_starts < static_cast<int>(minima.size())) {minima.resize(max_starts);}
        for (int i : minima) {starts_list.push_back(X[i]);}
    }

    // without a complete guess or a grid, a single run from whatever the parameters provide
    if (starts_list.empty()) {
        LevenbergMarquardt lm(get_recording_function(), parameters);
        Result res = lm.minimize();
        res.fevals = fevals;
        return res;
    }

    std::optional<Result> best;
    for (const auto& x0 : starts_list) {
        auto res = local(x0);
        if (!best.has_value() || res.fval < best->fval) {best = std::move(res);}
    }
    best->fevals = fevals;
    return *best;
}
