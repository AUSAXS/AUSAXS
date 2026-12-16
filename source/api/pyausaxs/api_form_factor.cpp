// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#include <api/pyausaxs/api_form_factor.h>

#include <api/ObjectStorage.h>
#include <form_factor/FormFactorInfo.h>
#include <form_factor/lookup/ExvTableManager.h>
#include <utility/Exceptions.h>

#include <algorithm>
#include <string>
#include <utility>
#include <vector>

using namespace ausaxs;
using namespace ausaxs::form_factor;

namespace {
struct _ff_valid_form_factor_types_obj {
    std::vector<std::string> types;
    std::vector<const char*> types_ptr;
};
}
int ff_valid_form_factor_types(
    const char*** types,
    int* n_types,
    int* status
) {return execute_with_catch([&]() {
    _ff_valid_form_factor_types_obj obj;
    for (int i = 0; i < form_factor::total_ff_count; ++i) {
        obj.types.emplace_back(form_factor::to_string(static_cast<form_factor::form_factor_t>(i)));
    }
    obj.types_ptr.resize(obj.types.size());
    for (size_t i = 0; i < obj.types.size(); ++i) {
        obj.types_ptr[i] = obj.types[i].c_str();
    }
    *n_types = static_cast<int>(obj.types.size());
    int id = api::ObjectStorage::register_object(std::move(obj));
    auto* ref = api::ObjectStorage::get_object<_ff_valid_form_factor_types_obj>(id);
    *types = ref->types_ptr.data();
    *status = 0;
    return id;
}, status);}

void ff_get_five_gaussian_coefficients(
    const char* element, 
    double* a, double* b, double* c,
    int* status
) {execute_with_catch([&]() {
    form_factor::form_factor_t type = from_string(element);
    if (!form_factor::detail::is_tabulated(type)) {
        throw except::invalid_argument("ff_get_five_gaussian_coefficients: No form factor is tabulated for \"" + std::string(element) + "\".");
    }
    const auto& coefficients = form_factor::get_info(type).xray_coefficients;
    std::ranges::copy(coefficients.a, a);
    std::ranges::copy(coefficients.b, b);
    *c = coefficients.c;
}, status);}

void ff_get_current_exv_volume(
    const char* element,
    double* volume,
    int* status
) {execute_with_catch([&]() {
    form_factor::form_factor_t type = from_string(element);
    const auto* table = ExvTableManager::get_current_exv_table();
    if (!table->contains(type)) {
        throw except::invalid_argument("ff_get_current_exv_volume: The current excluded volume table has no volume for \"" + std::string(element) + "\".");
    }
    *volume = table->get(type);
}, status);}

namespace {
struct _ff_get_current_exv_volumes_obj {
    std::vector<std::string> types;
    std::vector<const char*> types_ptr;
    std::vector<double> volumes;
};
}
int ff_get_current_exv_volumes(
    const char*** types,
    double** volumes,
    int* n_types,
    int* status
) {return execute_with_catch([&]() {
    const auto* table = ExvTableManager::get_current_exv_table();
    _ff_get_current_exv_volumes_obj obj;
    for (int i = 0; i < form_factor::total_ff_count; ++i) {
        auto type = static_cast<form_factor::form_factor_t>(i);
        if (!table->contains(type)) {continue;}
        obj.types.emplace_back(form_factor::to_string(type));
        obj.volumes.emplace_back(table->get(type));
    }
    int id = api::ObjectStorage::register_object(std::move(obj));
    auto* ref = api::ObjectStorage::get_object<_ff_get_current_exv_volumes_obj>(id);
    for (const auto& type : ref->types) {ref->types_ptr.emplace_back(type.c_str());}
    *types = ref->types_ptr.data();
    *volumes = ref->volumes.data();
    *n_types = static_cast<int>(ref->types.size());
    return id;
}, status);}
