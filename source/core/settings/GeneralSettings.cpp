// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#include <settings/GeneralSettings.h>

#include <form_factor/lookup/FormFactorManager.h>
#include <settings/SettingsIORegistry.h>
#include <utility/Exceptions.h>
#include <utility/StringUtils.h>

#include <algorithm>
#include <cstdlib>
#include <thread>

#ifdef __linux__
    #include <sched.h>
#endif

using namespace ausaxs;

namespace {
    // The CPUs this process may run on. Under Slurm, taskset or a container cpuset this is fewer than the
    // node's online CPUs, which is all that std::thread::hardware_concurrency() reports on Linux.
    int available_cpus() {
        #ifdef __linux__
            cpu_set_t set;
            CPU_ZERO(&set);
            if (sched_getaffinity(0, sizeof(set), &set) == 0) {
                if (int n = CPU_COUNT(&set); 0 < n) {return n;}
            }
            // fails only with EINVAL on machines with more than CPU_SETSIZE (1024) CPUs; fall through
        #endif
        return static_cast<int>(std::thread::hardware_concurrency());
    }
}

settings::Setting<bool> settings::general::verbose{true};
settings::Setting<bool> settings::general::warnings{true};
settings::Setting<bool> settings::general::offline{false};
settings::Setting<int> settings::general::threads{std::max(1, available_cpus()-1)};
settings::Setting<ausaxs::io::Folder> settings::general::output{ausaxs::io::Folder("output")};
settings::Setting<bool> settings::general::keep_hydrogens{
    false,
    [] (bool&) {
        ausaxs::form_factor::manager::rebuild(); // explicit hydrogens switch the exv tables to their _explicit_H variants
    }
};
settings::Setting<bool> settings::general::supplementary_plots{true};
settings::Setting<bool> settings::general::generate_plots{true};
settings::Setting<bool> settings::general::gpu{false};
settings::Setting<settings::general::QUnit> settings::general::input_q_unit{settings::general::QUnit::A};

settings::Setting<std::string> settings::general::gpu_library{""};

settings::Setting<std::string> settings::general::cache{[] () {
    const char* env_p = nullptr;

    #ifdef _WIN32
        env_p = std::getenv("LOCALAPPDATA");
        if (env_p) {
            return std::string(env_p) + "/ausaxs/";
        }
    #elif defined(__APPLE__)
        env_p = std::getenv("HOME");
        if (env_p) {
            return std::string(env_p) + "/Library/Caches/ausaxs/";
        }
    #else
        env_p = std::getenv("XDG_CACHE_HOME");
        if (env_p) {
            return std::string(env_p) + "/ausaxs/";
        }

        env_p = std::getenv("HOME");
        if (env_p) {
            return std::string(env_p) + "/.cache/ausaxs/";
        }
    #endif
    return output.value + "temp/";
}()};

std::string settings::general::helper::residue_folder() {
    std::string path = cache;
    if (!path.empty() && path.back() != '/' && path.back() != '\\') {path += '/';}
    return path + "residues/";
}

std::string settings::general::helper::gpu_folder() {
    std::string path = cache;
    if (!path.empty() && path.back() != '/' && path.back() != '\\') {path += '/';}
    return path + "gpu/";
}

int ausaxs::settings::general::detail::get_job_size(int n) {
    constexpr int jobs_per_thread = 8; // aim for this many jobs per thread
    constexpr int min_job_size = 64; // but never go below this to avoid excessive overhead from too many small jobs
    constexpr int max_job_size = 512;

    int threads = std::max<int>(1, settings::general::threads);
    return std::clamp(n/(jobs_per_thread*threads), min_job_size, max_job_size);
}

// declared before the section below registers the setting, so that the registration sees them
template<> std::string settings::io::detail::SettingRef<ausaxs::io::Folder>::get() const {return settingref.path();}
template<> void settings::io::detail::SettingRef<ausaxs::io::Folder>::set(const std::vector<std::string>& val) {
    if (val.size() != 1) {throw except::parse_error("settings: Option \"" + names.front() + "\" received too many settings.");}
    settingref = val[0];
}
template<> std::string settings::io::detail::SettingRef<ausaxs::io::Folder>::type() const {return "string";}
template<> bool settings::io::detail::SettingRef<ausaxs::io::Folder>::requires_quoting() const {return true;}

namespace {
    using namespace ausaxs::settings;
    settings::io::SettingSection general_section("General", {
        settings::io::create(general::verbose, {"verbose", "v"}),
        settings::io::create(general::warnings, {"warnings", "w"}),
        settings::io::create(general::threads, {"threads", "t"}),
        settings::io::create(general::output, {"output", "o"}),
        settings::io::create(general::cache, {"cache"}),
        settings::io::create(general::keep_hydrogens, {"keep_hydrogens"}),
        settings::io::create(general::supplementary_plots, {"supplementary_plots"}),
        settings::io::create(general::input_q_unit, {"unit"}),
        settings::io::create(general::offline, {"offline"}),
        settings::io::create(general::gpu, {"gpu"}),
        settings::io::create(general::gpu_library, {"gpu_library"})
    });
}

template<> std::string settings::io::detail::SettingRef<settings::general::QUnit>::get() const {
    switch (settingref) {
        case settings::general::QUnit::A: return "default_to_A";
        case settings::general::QUnit::NM: return "default_to_nm";
        case settings::general::QUnit::USER_A: return "A";
        case settings::general::QUnit::USER_NM: return "nm";
        default: return std::to_string(static_cast<int>(settingref));
    }
}

template<> void settings::io::detail::SettingRef<settings::general::QUnit>::set(const std::vector<std::string>& val) {
    auto str = utility::to_lowercase(val[0]);
    if (str == "a" || str == "å") {settingref = settings::general::QUnit::USER_A;}
    else if (str == "nm") {settingref = settings::general::QUnit::USER_NM;}
    else if (str == "default_to_a") {settingref = settings::general::QUnit::A;}
    else if (str == "default_to_nm") {settingref = settings::general::QUnit::NM;}
    else {throw ausaxs::except::invalid_argument("settings: Unknown value for q-unit: \"" + val[0] + "\"");}
}

template<> std::string settings::io::detail::SettingRef<settings::general::QUnit>::type() const {return "string";}

bool ausaxs::settings::general::helper::is_angstroms(QUnit u) {
    // QUnit::USER_A follows from QUnit::A due to the bit manipulation
    return static_cast<bool>(static_cast<char>(u) & static_cast<char>(QUnit::A));
}

bool ausaxs::settings::general::helper::is_nanometers(QUnit u) {
    // QUnit::USER_NM follows from QUnit::NM due to the bit manipulation
    return static_cast<bool>(static_cast<char>(u) & static_cast<char>(QUnit::NM));
}

bool ausaxs::settings::general::helper::is_user_defined(QUnit u) {
    return static_cast<bool>(static_cast<char>(u) & (1 << 3));
}