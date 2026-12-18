// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#pragma once

#include <utility/TypeTraits.h>

#include <iosfwd>

namespace ausaxs::hist::detail {
    /**
     * @brief A histogram bin that also tracks where its pairs lie: the summed weight and the weight-summed distance.
     *        The two are kept together in memory for cache locality in the distance calculations.
     */
    struct WeightedEntry {
        WeightedEntry();
        WeightedEntry(double value, double bin_center);

        /**
         * @brief Add a pair at @a distance with weight @a value to this bin.
         * @tparam N How many times the pair is counted.
         */
        template<int N>
        void add(float distance, double value);

        WeightedEntry operator+(const WeightedEntry& other) const;
        WeightedEntry& operator+=(const WeightedEntry& other);
        WeightedEntry operator-(const WeightedEntry& other) const;
        bool operator==(double other) const;
        
        double value = 0;           // sum of the pair weights
        double bin_center = 0;      // sum of the pair weights times their distances
    };

    WeightedEntry operator*(const WeightedEntry& entry, double factor);
    WeightedEntry operator*(double factor, const WeightedEntry& entry);
    std::ostream& operator<<(std::ostream& os, const WeightedEntry& entry);
}
static_assert(supports_nothrow_move_v<ausaxs::hist::detail::WeightedEntry>, "WeightedEntry should support nothrow move semantics.");



inline ausaxs::hist::detail::WeightedEntry::WeightedEntry() = default;
inline ausaxs::hist::detail::WeightedEntry::WeightedEntry(double value, double bin_center) : value(value), bin_center(bin_center) {}

template<int N>
inline void ausaxs::hist::detail::WeightedEntry::add(float distance, double value) {
    bin_center += N*value*distance;
    this->value += N*value;
}

inline ausaxs::hist::detail::WeightedEntry ausaxs::hist::detail::WeightedEntry::operator+(const WeightedEntry& other) const {
    return {value + other.value, bin_center + other.bin_center};
}

inline ausaxs::hist::detail::WeightedEntry& ausaxs::hist::detail::WeightedEntry::operator+=(const WeightedEntry& other) {
    value += other.value;
    bin_center += other.bin_center;
    return *this;
}

inline ausaxs::hist::detail::WeightedEntry ausaxs::hist::detail::WeightedEntry::operator-(const WeightedEntry& other) const {
    return {value - other.value, bin_center - other.bin_center};
}

inline bool ausaxs::hist::detail::WeightedEntry::operator==(double other) const {
    return value == other;
}

inline ausaxs::hist::detail::WeightedEntry ausaxs::hist::detail::operator*(const WeightedEntry& entry, double factor) {
    return {entry.value*factor, entry.bin_center*factor};
}

inline ausaxs::hist::detail::WeightedEntry ausaxs::hist::detail::operator*(double factor, const WeightedEntry& entry) {
    return entry*factor;
}