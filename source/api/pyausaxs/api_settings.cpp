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

using namespace ausaxs;

namespace {
    struct _get_setting_obj {
        std::string value;
        std::string type;
    };
}
int get_setting(
    const char* name,
    const char** value,
    const char** type,
    int* status
) {return execute_with_catch([&]() {
    std::string name_str(name);
    const auto& map = settings::io::detail::ISettingRef::get_stored_settings();
    if (!map.contains(name_str)) {throw except::invalid_argument("Unknown setting: \"" + name_str + "\"");}
    const auto& setting = map.at(name_str);
    auto obj_id = api::ObjectStorage::register_object(_get_setting_obj{
        .value = setting->get(),
        .type = setting->type()
    });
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

void set_neutron_d2o_fraction(
    double d2o_fraction,
    int* status
) {execute_with_catch([&]() {
    settings::scattering::neutron::set_d2o_fraction(d2o_fraction);
}, status);}

void get_neutron_d2o_fraction(
    double* d2o_fraction,
    int* status
) {execute_with_catch([&]() {
    *d2o_fraction = form_factor::neutron::d2o_fraction(settings::scattering::neutron::solvent_density);
}, status);}
