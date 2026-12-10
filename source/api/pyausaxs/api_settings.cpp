// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#include <api/pyausaxs/api_settings.h>

#include <api/ObjectStorage.h>
#include <constants/ConstantsAxes.h>
#include <form_factor/neutron/NeutronSolvent.h>
#include <settings/All.h>
#include <settings/SettingRef.h>
#include <settings/SettingsIO.h>
#include <utility/StringUtils.h>

#include <unordered_map>

using namespace ausaxs;

namespace {
    struct _get_setting_obj {
        std::string value;
        std::string type;
    };

    // Names that are not stored themselves, but read and write a stored setting in other terms.
    struct DerivedSetting {
        double (*get)();
        void (*set)(double);
    };
    const std::unordered_map<std::string, DerivedSetting> derived_settings = {
        {"neutron_d2o_fraction", {
            [] () {return form_factor::neutron::d2o_fraction(settings::scattering::neutron::solvent_density);},
            [] (double d2o_fraction) {settings::scattering::neutron::set_d2o_fraction(d2o_fraction);}
        }}
    };
}
int get_setting(
    const char* name,
    const char** value,
    const char** type,
    int* status
) {return execute_with_catch([&]() {
    std::string name_str(name);
    _get_setting_obj result;
    if (auto derived = derived_settings.find(name_str); derived != derived_settings.end()) {
        double x = derived->second.get();
        settings::io::detail::SettingRef<double> setting(x, {name_str});
        result = {.value = setting.get(), .type = setting.type()};
    } else {
        const auto& map = settings::io::detail::ISettingRef::get_stored_settings();
        if (!map.contains(name_str)) {throw except::invalid_argument("Unknown setting: \"" + name_str + "\"");}
        const auto& setting = map.at(name_str);
        result = {.value = setting->get(), .type = setting->type()};
    }
    auto obj_id = api::ObjectStorage::register_object(std::move(result));
    auto* obj = api::ObjectStorage::get_object<_get_setting_obj>(obj_id);
    *value = obj->value.c_str();
    *type = obj->type.c_str();
    return obj_id;
}, status);}

void set_setting(
    const char* name,
    const char* value,
    int* status
) {execute_with_catch([&]() {
    if (auto derived = derived_settings.find(name); derived != derived_settings.end()) {
        double x = 0;
        settings::io::detail::SettingRef<double>(x, {name}).set(utility::split_quoted(value, " \t"));
        derived->second.set(x);
        return;
    }
    const auto& map = settings::io::detail::ISettingRef::get_stored_settings();
    if (!map.contains(name)) {throw except::invalid_argument("Unknown setting: \"" + std::string(name) + "\"");}
    // split a multi-valued setting ("1 2 3", "0.5 2") the way settings::read does; a string is one value that may contain spaces
    const auto& setting = map.at(name);
    auto tokens = setting->requires_quoting() ? std::vector<std::string>{value} : utility::split_quoted(value, " \t");
    if (tokens.empty()) {tokens = {""};} // every set() may read its first value
    setting->set(tokens);
}, status);}

void save_settings(
    const char* path,
    int* status
) {execute_with_catch([&]() {
    settings::write(io::File(path));
}, status);}

void load_settings(
    const char* path,
    int* status
) {execute_with_catch([&]() {
    settings::read(io::ExistingFile(path));
}, status);}

void reset_settings(
    int* status
) {execute_with_catch([&]() {
    settings::reset();
}, status);}

namespace {
    struct _get_q_axis_obj {
        std::vector<double> q;
    };
}
int get_q_axis(
    const double** q,
    int* n_points,
    int* status
) {return execute_with_catch([&]() {
    auto obj_id = api::ObjectStorage::register_object(_get_q_axis_obj{
        .q = constants::axes::q_axis.sub_axis_covering(settings::axes::qmin, settings::axes::qmax).as_vector()
    });
    auto* obj = api::ObjectStorage::get_object<_get_q_axis_obj>(obj_id);
    *q = obj->q.data();
    *n_points = static_cast<int>(obj->q.size());
    return obj_id;
}, status);}
