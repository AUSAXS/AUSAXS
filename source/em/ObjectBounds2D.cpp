// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#include <em/ObjectBounds2D.h>

#include <utility/Limit.h>

#include <cassert>
#include <functional>
#include <numeric>

using namespace ausaxs::em;

ObjectBounds2D::ObjectBounds2D(int size_x, int size_y) : bounds(size_x, Limit(0, size_y)), N(size_x), M(size_y) {}

ObjectBounds2D::~ObjectBounds2D() = default;

void ObjectBounds2D::set_bounds(int x, const Limit& limit) {
    assert(x < N && "ObjectBounds2D::set_bounds: index is out of range");
    assert(limit.max <= M && "ObjectBounds2D::set_bounds: limit is out of bounds");
    bounds[x] = limit;
}

void ObjectBounds2D::set_bounds(int x, int min, int max) {
    set_bounds(x, Limit(min, max));
}

void ObjectBounds2D::set_min(int x, int min) {
    assert(x < N && "ObjectBounds2D::set_min: index is out of range");
    assert(min <= M && "ObjectBounds2D::set_min: limit is out of bounds");
    bounds[x].min = min;
}

void ObjectBounds2D::set_max(int x, int max) {
    assert(x < N && "ObjectBounds2D::set_max: index is out of range");
    assert(max <= M && "ObjectBounds2D::set_max: limit is out of bounds");
    bounds[x].max = max;
}

const ausaxs::Limit& ObjectBounds2D::operator[](int x) const {return bounds[x];}

int ObjectBounds2D::size_x() const {return N;}

int ObjectBounds2D::size_y() const {return M;}

bool ObjectBounds2D::empty() const {return bounded_area() == 0;}

int ObjectBounds2D::bounded_area() const {return std::transform_reduce(bounds.begin(), bounds.end(), 0, std::plus{}, [] (const Limit& limit) {return static_cast<int>(limit.max - limit.min);});}

int ObjectBounds2D::total_area() const {return N*M;}

bool ObjectBounds2D::operator==(const ObjectBounds2D& other) const = default;