// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#include <settings/SettingRef.h>

#include <utility/Exceptions.h>
#include <utility/Limit.h>
#include <utility/StringUtils.h>

#include <algorithm>
#include <cassert>
#include <utility>

using namespace ausaxs;

std::unordered_map<std::string, std::shared_ptr<settings::io::detail::ISettingRef>>& settings::io::detail::ISettingRef::get_stored_settings() {
    static std::unordered_map<std::string, std::shared_ptr<settings::io::detail::ISettingRef>> stored_settings;
    return stored_settings;
}

double settings::io::detail::ISettingRef::parse_double(const std::string& value) const {
    if (!utility::isnumeric(value)) {throw except::parse_error("settings: Option \"" + names.front() + "\" expects a number, but got \"" + value + "\".");}
    return std::stod(value);
}

int settings::io::detail::ISettingRef::parse_int(const std::string& value) const {
    if (!utility::isinteger(value)) {throw except::parse_error("settings: Option \"" + names.front() + "\" expects an integer, but got \"" + value + "\".");}
    return std::stoi(value);
}

template<> std::string ausaxs::settings::io::detail::SettingRef<std::string>::type() const {return "string";}
template<> std::string ausaxs::settings::io::detail::SettingRef<double>::type() const  {return "double";}
template<> std::string ausaxs::settings::io::detail::SettingRef<int>::type() const  {return "int";}
template<> std::string ausaxs::settings::io::detail::SettingRef<bool>::type() const  {return "bool";}
template<> std::string ausaxs::settings::io::detail::SettingRef<settings::hist::WeightedBins>::type() const {return "weighted-bins";}
template<> std::string ausaxs::settings::io::detail::SettingRef<std::vector<std::string>>::type() const {return "vector-string";}
template<> std::string ausaxs::settings::io::detail::SettingRef<std::vector<double>>::type() const {return "vector-double";}
template<> std::string ausaxs::settings::io::detail::SettingRef<std::vector<int>>::type() const {return "vector-int";}
template<> std::string ausaxs::settings::io::detail::SettingRef<ausaxs::Limit>::type() const {return "limit";}

// a plain string is usually a path, and a path may contain spaces
template<> bool ausaxs::settings::io::detail::SettingRef<std::string>::requires_quoting() const {return true;}

template<> std::string settings::io::detail::SettingRef<std::string>::get() const {return settingref;}
template<> std::string settings::io::detail::SettingRef<double>::get() const {return utility::to_exact_string(settingref);}
template<> std::string settings::io::detail::SettingRef<int>::get() const {return std::to_string(settingref);}
template<> std::string settings::io::detail::SettingRef<bool>::get() const {return std::to_string(static_cast<int>(settingref));}
template<> std::string settings::io::detail::SettingRef<settings::hist::WeightedBins>::get() const {
    switch (settingref.value) {
        case settings::hist::WeightedBins::Value::True: return "true";
        case settings::hist::WeightedBins::Value::False: return "false";
        case settings::hist::WeightedBins::Value::Auto: return "auto";
    }
    assert(false && "Settings::get_weighted_bins: invalid value.");
    std::unreachable();
}
template<> std::string settings::io::detail::SettingRef<Limit>::get() const {return utility::to_exact_string(settingref.min) + " " + utility::to_exact_string(settingref.max);}
template<> std::string settings::io::detail::SettingRef<std::vector<std::string>>::get() const {
    std::string str;
    std::ranges::for_each(settingref, [&str] (const std::string& s) {str += s + " ";});
    return str;
}
template<> std::string settings::io::detail::SettingRef<std::vector<double>>::get() const {
    std::string str;
    std::ranges::for_each(settingref, [&str] (double s) {str += utility::to_exact_string(s) + " ";});
    return str;
}
template<> std::string settings::io::detail::SettingRef<std::vector<int>>::get() const {
    std::string str;
    std::ranges::for_each(settingref, [&str] (int s) {str += std::to_string(s) + " ";});
    return str;
}


template<> void settings::io::detail::SettingRef<std::string>::set(const std::vector<std::string>& str) {
    if (str.size() != 1) {throw except::parse_error("Settings::SmartOption::parse: Option \"" + names.front() + "\" received too many settings.");}
    settingref = str[0];
}
template<> void settings::io::detail::SettingRef<bool>::set(const std::vector<std::string>& str) {
    if (str.size() != 1) {throw except::parse_error("Settings::SmartOption::parse: Option \"" + names.front() + "\" received too many settings.");}
    settingref = utility::parse_bool(str[0]);
}
template<> void settings::io::detail::SettingRef<settings::hist::WeightedBins>::set(const std::vector<std::string>& str) {
    settingref = hist::WeightedBins(str[0]);
}

template<> void settings::io::detail::SettingRef<double>::set(const std::vector<std::string>& str) {
    if (str.size() != 1) {throw except::parse_error("Settings::SmartOption::parse: Option \"" + names.front() + "\" received too many settings.");}
    settingref = parse_double(str[0]);
}
template<> void settings::io::detail::SettingRef<int>::set(const std::vector<std::string>& str) {
    if (str.size() != 1) {throw except::parse_error("Settings::SmartOption::parse: Option \"" + names.front() + "\" received too many settings.");}
    settingref = parse_int(str[0]);
}
template<> void settings::io::detail::SettingRef<std::vector<std::string>>::set(const std::vector<std::string>& str) {
    settingref = str;
}

template<> void settings::io::detail::SettingRef<Limit>::set(const std::vector<std::string>& str) {
    if (str.size() != 2) {throw except::parse_error("Settings::SmartOption::parse: Option \"" + names.front() + "\" received too many settings.");}
    settingref.min = parse_double(str[0]);
    settingref.max = parse_double(str[1]);
}

template<> void settings::io::detail::SettingRef<std::vector<double>>::set(const std::vector<std::string>& str) {
    std::vector<double> new_val;
    for (const auto& s : str) {
        if (s.empty() || s == " ") {continue;}
        new_val.push_back(parse_double(s));
    }
    if (new_val.empty()) {throw except::parse_error("Settings::SmartOption::parse: Option \"" + names.front() + "\" received no settings.");}
    settingref = std::move(new_val);
}
template<> void settings::io::detail::SettingRef<std::vector<int>>::set(const std::vector<std::string>& str) {
    std::vector<int> new_val;
    for (const auto& s : str) {
        if (s.empty() || s == " ") {continue;}
        new_val.push_back(parse_int(s));
    }
    if (new_val.empty()) {throw except::parse_error("Settings::SmartOption::parse: Option \"" + names.front() + "\" received no settings.");}
    settingref = std::move(new_val);
}