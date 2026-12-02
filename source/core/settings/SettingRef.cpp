// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#include <settings/SettingRef.h>

#include <utility/Exceptions.h>
#include <utility/Limit.h>
#include <utility/StringUtils.h>

#include <algorithm>
#include <array>
#include <cassert>
#include <cstdio>
#include <cstdlib>
#include <utility>

using namespace ausaxs;

std::unordered_map<std::string, std::shared_ptr<settings::io::detail::ISettingRef>>& settings::io::detail::ISettingRef::get_stored_settings() {
    static std::unordered_map<std::string, std::shared_ptr<settings::io::detail::ISettingRef>> stored_settings;
    return stored_settings;
}

namespace {
    // the shortest representation that reads back as the same double; std::to_string's fixed 6 decimals rounds 2.5e-7 to 0
    // not std::to_chars, as Apple's libc++ only has its floating-point overloads from macOS 13.3
    std::string to_exact_string(double value) {
        std::array<char, 32> buf;
        for (int precision = 1; precision < 17; ++precision) {
            std::snprintf(buf.data(), buf.size(), "%.*g", precision, value);
            if (std::strtod(buf.data(), nullptr) == value) {return buf.data();}
        }
        std::snprintf(buf.data(), buf.size(), "%.17g", value);
        return buf.data();
    }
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
template<> std::string settings::io::detail::SettingRef<double>::get() const {return to_exact_string(settingref);}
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
template<> std::string settings::io::detail::SettingRef<Limit>::get() const {return to_exact_string(settingref.min) + " " + to_exact_string(settingref.max);}
template<> std::string settings::io::detail::SettingRef<std::vector<std::string>>::get() const {
    std::string str;
    std::ranges::for_each(settingref, [&str] (const std::string& s) {str += s + " ";});
    return str;
}
template<> std::string settings::io::detail::SettingRef<std::vector<double>>::get() const {
    std::string str;
    std::ranges::for_each(settingref, [&str] (double s) {str += to_exact_string(s) + " ";});
    return str;
}
template<> std::string settings::io::detail::SettingRef<std::vector<int>>::get() const {
    std::string str;
    std::ranges::for_each(settingref, [&str] (int s) {str += std::to_string(s) + " ";});
    return str;
}


template<> void settings::io::detail::SettingRef<std::string>::set(const std::vector<std::string>& str) {
    if (str.size() != 1) {throw except::parse_error("Settings::SmartOption::parse: Option \"" + get() + "\" received too many settings.");}
    settingref = str[0];
}
template<> void settings::io::detail::SettingRef<bool>::set(const std::vector<std::string>& str) {
    if (str.size() != 1) {throw except::parse_error("Settings::SmartOption::parse: Option \"" + get() + "\" received too many settings.");}
    settingref = utility::parse_bool(str[0]);
}
template<> void settings::io::detail::SettingRef<settings::hist::WeightedBins>::set(const std::vector<std::string>& str) {
    settingref = hist::WeightedBins(str[0]);
}

template<> void settings::io::detail::SettingRef<double>::set(const std::vector<std::string>& str) {
    if (str.size() != 1) {throw except::parse_error("Settings::SmartOption::parse: Option \"" + get() + "\" received too many settings.");}
    settingref = std::stod(str[0]);
}
template<> void settings::io::detail::SettingRef<int>::set(const std::vector<std::string>& str) {
    if (str.size() != 1) {throw except::parse_error("Settings::SmartOption::parse: Option \"" + get() + "\" received too many settings.");}
    settingref = std::stoi(str[0]); 
}
template<> void settings::io::detail::SettingRef<std::vector<std::string>>::set(const std::vector<std::string>& str) {
    settingref = str;
}

template<> void settings::io::detail::SettingRef<Limit>::set(const std::vector<std::string>& str) {
    if (str.size() != 2) {throw except::parse_error("Settings::SmartOption::parse: Option \"" + get() + "\" received too many settings.");}
    settingref.min = std::stod(str[0]);
    settingref.max = std::stod(str[1]);
}

template<> void settings::io::detail::SettingRef<std::vector<double>>::set(const std::vector<std::string>& str) {
    std::vector<double> new_val;
    for (const auto& s : str) {
        if (s.empty() || s == " ") {continue;}
        new_val.push_back(std::stod(s));
    }
    if (new_val.empty()) {throw except::parse_error("Settings::SmartOption::parse: Option \"" + get() + "\" received no settings.");}
    settingref = std::move(new_val);
}
template<> void settings::io::detail::SettingRef<std::vector<int>>::set(const std::vector<std::string>& str) {
    std::vector<int> new_val;
    for (const auto& s : str) {
        if (s.empty() || s == " ") {continue;}
        new_val.push_back(std::stoi(s));
    }
    if (new_val.empty()) {throw except::parse_error("Settings::SmartOption::parse: Option \"" + get() + "\" received no settings.");}
    settingref = std::move(new_val);
}