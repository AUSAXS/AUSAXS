// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#include <rigidbody/selection/ParameterMaskStrategy.h>

#include <utility/Random.h>

#include <cassert>
#include <random>

using namespace ausaxs::rigidbody::selection;

ParameterMask ParameterMaskStrategy::next() {
    assert(!masks.empty() && "ParameterMaskStrategy::next: no masks to choose from.");
    int size = static_cast<int>(masks.size());
    if (random) {return masks[std::uniform_int_distribution<int>(0, size-1)(ausaxs::random::generator())];}
    int current = step;
    step = (step + 1) % size;
    return masks[current];
}
