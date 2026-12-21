// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#pragma once

#include <settings/HistogramSettings.h>
#include <settings/SettingsHelper.h>
#include <utility/UtilityFwd.h>

#include <cassert>
#include <memory>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace ausaxs::settings::io::detail {
    /**
     * @brief Virtual interface for a reference to some setting. 
     */
    struct ISettingRef {
        ISettingRef(const std::vector<std::string>& name) : names(name) {}
        virtual ~ISettingRef() = default;

        /**
         * @brief Set the setting value.
         */
        virtual void set(const std::vector<std::string>&) = 0;

        /**
         * @brief Get the setting value as a string.
         */
        virtual std::string get() const = 0;

        /**
         * @brief Get the type of the setting as a string. This is primarily used for introspection in the Python wrapper.
         */
        virtual std::string type() const = 0;

        /**
         * @brief Whether get() returns a single value that may itself contain whitespace, and so has to be quoted
         *        when written to a settings file for set() to read it back as one value.
         */
        virtual bool requires_quoting() const {return false;}

        /**
         * @brief Restore the default value.
         */
        virtual void reset_value() = 0;

        std::vector<std::string> names; // The name of the setting.

        /**
         * @brief Get the map from setting names to value references.
         * 
         * This map contains all aliases for all settings after initialization.
         */
        static std::unordered_map<std::string, std::shared_ptr<ISettingRef>>& get_stored_settings();

    protected:
        /**
         * @brief Parse a whole string as a number for this setting, or throw a parse_error naming the setting and the value.
         */
        double parse_double(const std::string& value) const;
        int parse_int(const std::string& value) const; //< @copydoc parse_double
    };

    /**
     * @brief A typed reference to a setting, allowing it to be read and written as strings.
     */
    template<typename T> struct SettingRef : public ISettingRef {
        SettingRef(T& setting, const std::vector<std::string>& names) : ISettingRef(names), settingref(setting) {}
        ~SettingRef() override = default;

        // every registered setting type has a specialization in SettingRef.cpp; the assert output names T through the function signature
        void set(const std::vector<std::string>& /*unused*/) override {
            assert(false && "settings::io::detail::SettingRef::set: missing implementation for this type.");
        }

        std::string get() const override {
            assert(false && "settings::io::detail::SettingRef::get: missing implementation for this type.");
            std::unreachable();
        }

        std::string type() const override {
            assert(false && "settings::io::detail::SettingRef::type: missing implementation for this type.");
            std::unreachable();
        }

        bool requires_quoting() const override {return false;}

        // only the Setting<T> specialization below is registered, and it overrides this
        void reset_value() override {
            assert(false && "settings::io::detail::SettingRef::reset: a plain reference has no default value.");
        }

        T& settingref; // A reference to the setting.
    };

    // Specialization for Setting<T> wrapper
    template<typename T>
    struct SettingRef<ausaxs::settings::detail::Setting<T>> : public ISettingRef {
        SettingRef(ausaxs::settings::detail::Setting<T>& setting, const std::vector<std::string>& names) : ISettingRef(names), settingref(setting) {}
        ~SettingRef() override = default;

        void set(const std::vector<std::string>& values) override {
            // Delegate to SettingRef<T>
            SettingRef<T> ref(settingref.value, names);
            ref.set(values);
            if (settingref.on_change) {settingref.on_change(settingref.value);}
        }

        std::string get() const override {
            // Delegate to SettingRef<T>
            SettingRef<T> ref(const_cast<T&>(settingref.value), names);
            return ref.get();
        }

        std::string type() const override {
            // Delegate to SettingRef<T>
            SettingRef<T> ref(const_cast<T&>(settingref.value), names);
            return ref.type();
        }

        bool requires_quoting() const override {
            // Delegate to SettingRef<T>
            SettingRef<T> ref(const_cast<T&>(settingref.value), names);
            return ref.requires_quoting();
        }

        void reset_value() override {settingref.reset();}

        ausaxs::settings::detail::Setting<T>& settingref;
    };
}

template<> std::string ausaxs::settings::io::detail::SettingRef<std::string>::type() const;
template<> std::string ausaxs::settings::io::detail::SettingRef<double>::type() const;
template<> std::string ausaxs::settings::io::detail::SettingRef<int>::type() const;

template<> std::string ausaxs::settings::io::detail::SettingRef<bool>::type() const;
template<> std::string ausaxs::settings::io::detail::SettingRef<ausaxs::settings::hist::WeightedBins>::type() const;
template<> std::string ausaxs::settings::io::detail::SettingRef<std::vector<std::string>>::type() const;
template<> std::string ausaxs::settings::io::detail::SettingRef<std::vector<double>>::type() const;
template<> std::string ausaxs::settings::io::detail::SettingRef<std::vector<int>>::type() const;
template<> std::string ausaxs::settings::io::detail::SettingRef<ausaxs::Limit>::type() const;

template<> bool ausaxs::settings::io::detail::SettingRef<std::string>::requires_quoting() const;

template<> std::string ausaxs::settings::io::detail::SettingRef<std::string>::get() const;
template<> std::string ausaxs::settings::io::detail::SettingRef<double>::get() const;
template<> std::string ausaxs::settings::io::detail::SettingRef<int>::get() const;

template<> std::string ausaxs::settings::io::detail::SettingRef<bool>::get() const;
template<> std::string ausaxs::settings::io::detail::SettingRef<ausaxs::settings::hist::WeightedBins>::get() const;
template<> std::string ausaxs::settings::io::detail::SettingRef<std::vector<std::string>>::get() const;
template<> std::string ausaxs::settings::io::detail::SettingRef<std::vector<double>>::get() const;
template<> std::string ausaxs::settings::io::detail::SettingRef<std::vector<int>>::get() const;
template<> std::string ausaxs::settings::io::detail::SettingRef<ausaxs::Limit>::get() const;

template<> void ausaxs::settings::io::detail::SettingRef<std::string>::set(const std::vector<std::string>& str);
template<> void ausaxs::settings::io::detail::SettingRef<bool>::set(const std::vector<std::string>& str);
template<> void ausaxs::settings::io::detail::SettingRef<ausaxs::settings::hist::WeightedBins>::set(const std::vector<std::string>& str);
template<> void ausaxs::settings::io::detail::SettingRef<double>::set(const std::vector<std::string>& str);
template<> void ausaxs::settings::io::detail::SettingRef<int>::set(const std::vector<std::string>& str);

template<> void ausaxs::settings::io::detail::SettingRef<std::vector<std::string>>::set(const std::vector<std::string>& str);
template<> void ausaxs::settings::io::detail::SettingRef<std::vector<double>>::set(const std::vector<std::string>& str);
template<> void ausaxs::settings::io::detail::SettingRef<std::vector<int>>::set(const std::vector<std::string>& str);
template<> void ausaxs::settings::io::detail::SettingRef<ausaxs::Limit>::set(const std::vector<std::string>& str);