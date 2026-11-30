// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#include <settings/SettingsIORegistry.h>

#include <settings/InternalState.h>
#include <settings/SettingsIO.h>
#include <utility/observer_ptr.h>

#include <cassert>
#include <iostream>

using namespace ausaxs;
using namespace ausaxs::settings::io;

std::vector<observer_ptr<SettingSection>>& SettingSection::get_sections() {
    static std::vector<observer_ptr<SettingSection>> sections;
    return sections;
}

SettingSection::SettingSection(std::string_view name, std::initializer_list<std::shared_ptr<detail::ISettingRef>> settings) : name(name), settings(settings) {
    auto& stored_settings = detail::ISettingRef::get_stored_settings();
    for (const auto& setting : settings) {
        for (auto& name : setting->names) {
            assert([&]() -> bool {
                if (!stored_settings.contains(name)) {return true;}
                std::cerr << "Settings::add: Duplicate setting name: \"" << name << "\"." << std::endl;
                return false;
            }() && "Settings::add: Duplicate setting name.");
            stored_settings[name] = setting;
        }
    }
    get_sections().push_back(this);
}

void ausaxs::settings::reset() {
    for (const auto& section : SettingSection::get_sections()) {
        for (const auto& setting : section->settings) {setting->reset_value();}
    }
    internal_state::reset();
}