// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#include <settings/MoleculeSettings.h>

#include <settings/SettingsIORegistry.h>
#include <utility/Exceptions.h>
#include <utility/StringUtils.h>

using namespace ausaxs;

settings::Setting<bool> settings::molecule::implicit_hydrogens{true};
settings::Setting<bool> settings::molecule::allow_unknown_residues{false};
settings::Setting<bool> settings::molecule::allow_unknown_atoms{false};
settings::Setting<bool> settings::molecule::force_field_residue_names{false};

namespace {
    using namespace ausaxs::settings;
    settings::io::SettingSection molecule_section("Molecule", {
        settings::io::create(molecule::allow_unknown_atoms, "allow_unknown_atoms"),
        settings::io::create(molecule::allow_unknown_residues, "allow_unknown_residues"),
        settings::io::create(molecule::implicit_hydrogens, "implicit_hydrogens"),
        settings::io::create(molecule::force_field_residue_names, "force_field_residue_names"),
    });

    settings::io::SettingSection hydrate_section("Hydrate", {
        settings::io::create(hydrate::hydration_strategy, "hydration_strategy"),
        settings::io::create(hydrate::culling_strategy, "culling_strategy"),
        settings::io::create(hydrate::hydration_noise, "hydration_noise")
    });
}

settings::Setting<settings::hydrate::HydrationStrategy> settings::hydrate::hydration_strategy{HydrationStrategy::RadialStrategy};
settings::Setting<settings::hydrate::CullingStrategy> settings::hydrate::culling_strategy{CullingStrategy::NoStrategy};
settings::Setting<double> settings::hydrate::shell_correction{-0.35};
settings::Setting<double> settings::hydrate::hydration_noise{0.75};

// get() writes the strategy by name, so it reads back as a string
template<> std::string settings::io::detail::SettingRef<settings::hydrate::HydrationStrategy>::type() const {return "string";}
template<> std::string settings::io::detail::SettingRef<settings::hydrate::HydrationStrategy>::get() const {
    switch (settingref) {
        case settings::hydrate::HydrationStrategy::RadialStrategy: return "radial";
        case settings::hydrate::HydrationStrategy::AxesStrategy: return "axes";
        case settings::hydrate::HydrationStrategy::JanStrategy: return "jan";
        case settings::hydrate::HydrationStrategy::PepsiStrategy: return "pepsi";
        case settings::hydrate::HydrationStrategy::NoStrategy: return "none";
        default: return std::to_string(static_cast<int>(settingref));
    }
}

template<> void settings::io::detail::SettingRef<settings::hydrate::HydrationStrategy>::set(const std::vector<std::string>& val) {
    auto str = utility::to_lowercase(val[0]); 
    if (str == "radial") {settingref = settings::hydrate::HydrationStrategy::RadialStrategy;}
    else if (str == "axes") {settingref = settings::hydrate::HydrationStrategy::AxesStrategy;}
    else if (str == "jan") {settingref = settings::hydrate::HydrationStrategy::JanStrategy;}
    else if (str == "pepsi") {settingref = settings::hydrate::HydrationStrategy::PepsiStrategy;}
    else if (str == "none") {settingref = settings::hydrate::HydrationStrategy::NoStrategy;}
    else {
        throw except::io_error("settings::hydrate::placement_strategy: Unkown HydrationStrategy \"" + str + "\". Did you forget to add parsing support for it in MoleculeSettings.cpp?");
    }
}

template<> std::string settings::io::detail::SettingRef<settings::hydrate::CullingStrategy>::type() const {return "int";}
template<> std::string settings::io::detail::SettingRef<settings::hydrate::CullingStrategy>::get() const {return std::to_string(static_cast<int>(settingref));}
template<> void settings::io::detail::SettingRef<settings::hydrate::CullingStrategy>::set(const std::vector<std::string>& val) {
    settingref = static_cast<settings::hydrate::CullingStrategy>(std::stoi(val[0]));
}