// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#pragma once

#include <constants/ConstantsAxes.h>
#include <hist/detail/CompactCoordinates.h>
#include <hist/distribution/detail/WeightedEntry.h>

#include <cassert>
#include <cstdint>
#include <span>
#include <type_traits>

namespace ausaxs::hist::detail {
    /**
     * @brief A bin of either kind of distance distribution: a bare value, or one that also tracks the weighted centre of the bin.
     */
    template<typename Entry>
    concept BinEntry = std::is_same_v<Entry, double> || std::is_same_v<Entry, WeightedEntry>;

    /**
     * @brief The bins of a whole distribution, as the evaluators take them.
     */
    template<typename Distribution>
    inline std::span<typename Distribution::value_type> bins(Distribution& distribution) {
        return {&*distribution.begin(), static_cast<std::size_t>(distribution.size())};
    }

    /**
     * @brief Add a pair at @a distance to its @a bin, counted @a factor times.
     *        With @a unit_weights the pair weighs 1, and @a weight is never read, since the kernels leave it unset.
     */
    template<int factor, bool unit_weights, BinEntry Entry>
    inline void accumulate(std::span<Entry> p, std::int32_t bin, float distance, [[maybe_unused]] const float* weight) {
        assert(0 <= bin && bin < static_cast<std::int32_t>(p.size()) && "hist::detail::accumulate: bin index out of bounds.");
        if constexpr (unit_weights) {
            if constexpr (std::is_same_v<Entry, WeightedEntry>) {
                p[bin].template add<factor>(distance, 1.0);
            } else {
                p[bin] += factor;
            }
        } else if constexpr (std::is_same_v<Entry, WeightedEntry>) {
            p[bin].template add<factor>(distance, *weight);
        } else {
            p[bin] += factor * *weight;
        }
    }

    // The evaluators are forced inline into the pair loops of CPUKernel.h. clang decides on inlining before it vectorizes, so it
    // sees xyzw::evaluate_N_scalar fully unrolled into 16 scalar copies, and keeps evaluate16 out of line as too costly. That is
    // the kernel of the WebAssembly and Apple builds; in the WebAssembly build, the profile took 2.4x as long. gcc inlines it.
    template<int factor, bool unit_weights = false, BinEntry Entry>
    [[gnu::always_inline]] inline void evaluate16(std::span<Entry> p, const CompactCoordinates& data_i, const CompactCoordinates& data_j, int i, int j, float inv_width) {
        if constexpr (std::is_same_v<Entry, WeightedEntry>) {
            xyzw::HexaEvaluatedResult res = xyzw::evaluate_16<unit_weights>(data_i.atom(i), data_j.block(j), inv_width);
            for (int k = 0; k < 16; ++k) {accumulate<factor, unit_weights>(p, res.distance_bins[k], res.distances[k], res.weights.data()+k);}
        } else {
            xyzw::HexaEvaluatedResultRounded res = xyzw::evaluate_rounded_16<unit_weights>(data_i.atom(i), data_j.block(j), inv_width);
            for (int k = 0; k < 16; ++k) {accumulate<factor, unit_weights>(p, res.distance_bins[k], 0, res.weights.data()+k);}
        }
    }

    template<int factor, bool unit_weights = false, BinEntry Entry>
    [[gnu::always_inline]] inline void evaluate8(std::span<Entry> p, const CompactCoordinates& data_i, const CompactCoordinates& data_j, int i, int j, float inv_width) {
        if constexpr (std::is_same_v<Entry, WeightedEntry>) {
            xyzw::OctoEvaluatedResult res = xyzw::evaluate_8<unit_weights>(data_i.atom(i), data_j.block(j), inv_width);
            for (int k = 0; k < 8; ++k) {accumulate<factor, unit_weights>(p, res.distance_bins[k], res.distances[k], res.weights.data()+k);}
        } else {
            xyzw::OctoEvaluatedResultRounded res = xyzw::evaluate_rounded_8<unit_weights>(data_i.atom(i), data_j.block(j), inv_width);
            for (int k = 0; k < 8; ++k) {accumulate<factor, unit_weights>(p, res.distance_bins[k], 0, res.weights.data()+k);}
        }
    }

    template<int factor, bool unit_weights = false, BinEntry Entry>
    [[gnu::always_inline]] inline void evaluate4(std::span<Entry> p, const CompactCoordinates& data_i, const CompactCoordinates& data_j, int i, int j, float inv_width) {
        if constexpr (std::is_same_v<Entry, WeightedEntry>) {
            xyzw::QuadEvaluatedResult res = xyzw::evaluate_4<unit_weights>(data_i.atom(i), data_j.block(j), inv_width);
            for (int k = 0; k < 4; ++k) {accumulate<factor, unit_weights>(p, res.distance_bins[k], res.distances[k], res.weights.data()+k);}
        } else {
            xyzw::QuadEvaluatedResultRounded res = xyzw::evaluate_rounded_4<unit_weights>(data_i.atom(i), data_j.block(j), inv_width);
            for (int k = 0; k < 4; ++k) {accumulate<factor, unit_weights>(p, res.distance_bins[k], 0, res.weights.data()+k);}
        }
    }

    template<int factor, bool unit_weights = false, BinEntry Entry>
    [[gnu::always_inline]] inline void evaluate1(std::span<Entry> p, const CompactCoordinates& data_i, const CompactCoordinates& data_j, int i, int j, float inv_width) {
        if constexpr (std::is_same_v<Entry, WeightedEntry>) {
            xyzw::EvaluatedResult res = xyzw::evaluate<unit_weights>(data_i.atom(i), data_j.block(j), inv_width);
            accumulate<factor, unit_weights>(p, res.distance_bin, res.distance, &res.weight);
        } else {
            xyzw::EvaluatedResultRounded res = xyzw::evaluate_rounded<unit_weights>(data_i.atom(i), data_j.block(j), inv_width);
            accumulate<factor, unit_weights>(p, res.distance_bin, 0, &res.weight);
        }
    }
}
