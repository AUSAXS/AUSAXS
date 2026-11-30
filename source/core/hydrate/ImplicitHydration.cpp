// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#include <hydrate/ImplicitHydration.h>

#include <cassert>
#include <utility>

using namespace ausaxs;

hydrate::ImplicitHydration::ImplicitHydration() = default;

hydrate::ImplicitHydration::~ImplicitHydration() = default;

void hydrate::ImplicitHydration::clear() {assert(false && "ImplicitHydration::clear: Not implemented.");}

std::unique_ptr<hydrate::Hydration> hydrate::ImplicitHydration::clone() const {
    assert(false && "ImplicitHydration::clone: Not implemented.");
    std::unreachable();
}