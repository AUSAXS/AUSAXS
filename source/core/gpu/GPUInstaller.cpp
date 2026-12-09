// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#include <gpu/GPUInstaller.h>

#include <gpu/GPULoader.h>
#include <io/File.h>
#include <settings/GeneralSettings.h>
#include <utility/Console.h>
#include <utility/Download.h>
#include <utility/Exceptions.h>

#ifdef AUSAXS_GPU_DOWNLOADER
    #include <miniz.h> // NOLINT
#endif

#include <algorithm>
#include <array>
#include <charconv>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <memory>
#include <string_view>
#include <unordered_set>
#include <utility>
#include <vector>

using namespace ausaxs;
using namespace ausaxs::gpu;
namespace fs = std::filesystem;

namespace {
    constexpr const char* release_url = "https://github.com/AUSAXS/AUSAXS-GPU/releases/";

    // Written last, once the backend has loaded. Its absence marks an installation that did not finish, which the loader then ignores.
    // Holds the installation's settings; see installer::settings().
    constexpr const char* settings_name = "settings.txt";

    io::File settings_file(const io::Folder& folder) {
        return {folder.path() + "/" + settings_name};
    }

    // the settings that belong to the installation itself; every other one is the backend's
    constexpr std::string_view source_key = "source";
    constexpr std::string_view device_key = "device";

    io::File library_file(const io::Folder& folder) {
        return {folder.path() + "/" + std::string(GPULoader::library_name())};
    }

    // Beside the install folder rather than inside it, so it is never part of what it unpacks.
    io::Folder staging_folder(const io::Folder& folder) {
        return {folder.path() + ".staging"};
    }

    // Its presence turns the GPU on by default. Created once a usable GPU has been chosen, and kept in the cache rather than the install folder
    // so turning the GPU off and on never touches the installation itself.
    io::File toggle_file(const io::Folder& folder) {
        return {(fs::path(folder.path()).parent_path()/".autotoggle_gpu").string()};
    }

    // Lists every path an installation put into the install folder, relative to it, one per line. Only what is listed is ever deleted, so
    // anything else in the folder is left alone. It is kept beside the folder rather than inside it, so it is never part of what it lists.
    io::File record_file(const io::Folder& folder) {
        return {folder.path() + ".record"};
    }

    /**
     * @brief The paths listed in @a record, or none if there is no record.
     */
    std::vector<fs::path> read_record(const io::File& record) {
        std::vector<fs::path> entries;
        std::ifstream in(record.path());
        for (std::string line; std::getline(in, line);) {
            if (line.empty()) {continue;}
            entries.push_back(fs::path(line).lexically_normal());
        }
        return entries;
    }

    void write_record(const io::File& record, const std::vector<fs::path>& entries) {
        std::string contents;
        for (const auto& entry : entries) {contents += entry.generic_string() + "\n";}
        record.create(contents);
    }

    /**
     * @brief Every path inside @a folder, relative to it. Symbolic links are listed, but not followed.
     */
    std::vector<fs::path> list_contents(const io::Folder& folder) {
        std::vector<fs::path> entries;
        fs::path base = folder.path();
        for (const auto& entry : fs::recursive_directory_iterator(base)) {
            entries.push_back(entry.path().lexically_relative(base));
        }
        return entries;
    }

    /**
     * @brief Delete the paths @a entries lists from @a folder, and nothing else.
     *
     * A listed directory is deleted only once it is empty, so one the user has since added files to is kept, along with those files.
     * The folder itself is always kept.
     *
     * @throws except::runtime_error if a listed path could not be deleted.
     */
    void uninstall(const io::Folder& folder, std::vector<fs::path> entries) {
        if (!folder.exists()) {return;} // nothing to delete
        fs::path base = folder.path();

        // a directory sorts before everything inside it, so in reverse order its contents are deleted first
        std::ranges::sort(entries, std::greater<>());
        std::error_code ec;
        for (const auto& entry : entries) {
            fs::path target = base/entry;
            auto status = fs::symlink_status(target, ec);
            if (ec || !fs::exists(status)) {continue;} // already gone
            if (fs::is_directory(status) && !fs::is_empty(target, ec)) {continue;}
            fs::remove(target, ec);
            if (ec) {
                throw except::runtime_error(
                    "gpu::installer: could not delete \"" + target.string() + "\": " + ec.message() + "."
                );
            }
        }
    }

    /**
     * @brief Delete @a folder if it is empty.
     *
     * @return Whether it is gone.
     */
    bool remove_if_empty(const io::Folder& folder) {
        if (!folder.exists()) {return true;}
        std::error_code ec;
        if (!fs::is_empty(folder.path(), ec) || ec) {return false;}
        return fs::remove(folder.path(), ec);
    }

    // Best effort, for cleaning up after a failure that is already being reported.
    template<typename T>
    void discard(const T& path) noexcept {
        try {path.remove();} catch (...) {}
    }

    // Best effort: delete an installation that failed, along with its record.
    void discard_installation(const io::Folder& folder, const std::vector<fs::path>& entries, const io::File& record) noexcept {
        try {
            uninstall(folder, entries);
            remove_if_empty(folder);
            record.remove();
        } catch (...) {}
    }

    #ifdef AUSAXS_GPU_DOWNLOADER
        std::string zip_error(mz_zip_archive& archive) {
            return mz_zip_get_error_string(mz_zip_get_last_error(&archive));
        }

        /**
         * @brief Unpack @a zip into @a destination. Each entry's CRC is checked as it is unpacked, which catches a corrupt or truncated download.
         */
        void extract(const io::File& zip, const io::Folder& destination) {
            mz_zip_archive archive{};
            if (!static_cast<bool>(mz_zip_reader_init_file(&archive, zip.path().c_str(), 0))) {
                throw except::runtime_error("gpu::installer: \"" + zip.path() + "\" is not a readable zip archive: " + zip_error(archive));
            }
            std::unique_ptr<mz_zip_archive, mz_bool(*)(mz_zip_archive*)> guard(&archive, &mz_zip_reader_end);

            mz_uint count = mz_zip_reader_get_num_files(&archive);
            for (mz_uint i = 0; i < count; ++i) {
                mz_zip_archive_file_stat stat;
                if (!static_cast<bool>(mz_zip_reader_file_stat(&archive, i, &stat))) {
                    throw except::runtime_error("gpu::installer: could not read entry " + std::to_string(i) + " of the archive: " + zip_error(archive));
                }

                // an entry must not reach outside the destination, whatever the archive says
                fs::path relative = fs::path(stat.m_filename).lexically_normal();
                if (relative.empty() || relative.has_root_path() || *relative.begin() == "..") {
                    throw except::runtime_error("gpu::installer: the archive contains an unsafe path: \"" + std::string(stat.m_filename) + "\"");
                }
                fs::path target = fs::path(destination.path())/relative;
                if (static_cast<bool>(mz_zip_reader_is_file_a_directory(&archive, i))) {
                    fs::create_directories(target);
                    continue;
                }
                fs::create_directories(target.parent_path());

                std::ofstream out(target, std::ios::binary);
                if (!out) {throw except::runtime_error("gpu::installer: could not create \"" + target.string() + "\"");}
                auto write = [] (void* opaque, mz_uint64, const void* buffer, size_t n) -> size_t {
                    auto& out = *static_cast<std::ofstream*>(opaque);
                    out.write(static_cast<const char*>(buffer), static_cast<std::streamsize>(n));
                    return out ? n : 0;
                };
                if (!static_cast<bool>(mz_zip_reader_extract_to_callback(&archive, i, write, &out, 0))) {
                    throw except::runtime_error("gpu::installer: could not unpack \"" + std::string(stat.m_filename) + "\": " + zip_error(archive));
                }
                out.close();
                if (!out) {throw except::runtime_error("gpu::installer: could not write \"" + target.string() + "\"");}

                #ifndef _WIN32
                    // the runtime runs the bundled LLVM tools to compile kernels, so their executable bits must survive
                    constexpr int unix_host = 3;
                    if ((stat.m_version_made_by >> 8) == unix_host && static_cast<bool>(((stat.m_external_attr >> 16) & 0111))) {
                        fs::permissions(target, fs::perms::owner_exec | fs::perms::group_exec | fs::perms::others_exec, fs::perm_options::add);
                    }
                #endif
            }
        }
    #endif
}

bool installer::supported() {
    #ifdef AUSAXS_GPU_DOWNLOADER
        return true;
    #else
        return false;
    #endif
}

std::string installer::asset_name() {
    #if defined(_WIN32) && (defined(_M_X64) || defined(__x86_64__))
        return "ausaxs-gpu-windows-x64.zip";
    #elif defined(__APPLE__) && (defined(__aarch64__) || defined(__arm64__))
        return "ausaxs-gpu-macos-arm64.zip";
    #elif defined(__linux__) && defined(__x86_64__)
        return "ausaxs-gpu-linux-x64.zip";
    #else
        return "";
    #endif
}

std::string installer::asset_url() {
    // one release per ABI version, so every version of AUSAXS finds a backend it can load, whatever has been released since
    return release_url + std::string("download/") + release_tag() + "/" + asset_name();
}

std::string installer::release_tag() {
    return "abi-" + std::to_string(abi::version);
}

io::Folder installer::folder() {
    return {settings::general::helper::gpu_folder()};
}

io::File installer::installed_library() {
    io::Folder folder = installer::folder();
    io::File library = library_file(folder);
    if (!settings_file(folder).exists() || !library.exists()) {return {};}
    return library;
}

namespace {
    /**
     * @brief Marks the installation in @a folder complete, which must only be done once its backend has loaded.
     *
     * Any tuning constants are dropped, since they were chosen for the backend and device this replaces.
     */
    void write_settings(const io::Folder& folder, const std::string& source, const std::string& device) {
        std::string contents = std::string(source_key) + " " + source + "\n";
        if (!device.empty()) {contents += std::string(device_key) + " " + device + "\n";}
        settings_file(folder).create(contents);
    }

    // The value of @a key in the settings of a complete installation, or empty if there is none.
    std::string setting(std::string_view key) {
        for (const auto& [k, value] : installer::settings()) {
            if (k == key) {return value;}
        }
        return {};
    }

    // Report the outcome of testing a backend that loaded. @a what starts the message, e.g. "Installed the GPU backend".
    void report(const std::string& what, const GPULoader::Probe& probe) {
        if (probe.chosen && probe.selected.empty()) {
            console::print_text("No GPU will be used. The backend is kept, so run \"ausaxs gpu install\" again if you change your mind.");
            return;
        }
        if (probe.available) {console::print_success(what + ". Device: " + probe.device);}
        else {
            console::print_warning(
                what + ", but the backend found no usable device on this machine" +
                (probe.error.empty() ? std::string() : " (" + probe.error + ")") + "."
            );
            console::print_warning("If this machine has a GPU, it is usually missing a driver. See " + std::string(GPULoader::troubleshooting_url) + " for common fixes.");
        }
        if (!installer::enabled()) {
            console::print_text("The GPU is not used by default. Choose a usable one with \"ausaxs gpu install\" in a terminal, or pass --gpu.");
        }
    }

    /**
     * @brief Refuse to install @a entries if a top-level one already exists in @a folder without being from an earlier installation.
     *
     * Called before anything is changed, so a refusal changes nothing.
     */
    void check_replaceable(const io::Folder& folder, const std::vector<fs::path>& entries, const std::vector<fs::path>& previous) {
        for (const auto& entry : entries) {
            if (entry.has_parent_path() || std::ranges::find(previous, entry) != previous.end()) {continue;}
            std::error_code ec;
            if (fs::exists(fs::symlink_status(fs::path(folder.path())/entry, ec))) {
                throw except::runtime_error(
                    "gpu::installer: refusing to install into \"" + folder.path() + "\": it already holds \"" + entry.string() + "\", "
                    "which is not from an earlier installation"
                );
            }
        }
    }

    /**
     * @brief Replace any existing installation with a link to @a library, so a rebuilt backend is used without installing it again.
     *
     * The library is tested where it is before anything is changed, so one that cannot be loaded leaves the existing installation alone.
     */
    void link_library(const io::File& library, const GPULoader::DeviceChooser& choose) {
        io::Folder folder = installer::folder();
        io::File record = record_file(folder);
        std::vector<fs::path> previous = read_record(record);
        std::vector<fs::path> entries{fs::path(GPULoader::library_name()), fs::path(settings_name)};
        check_replaceable(folder, entries, previous);

        std::string target = fs::absolute(library.path()).string();
        console::print_text("Testing " + target + ". This may take a few seconds while the kernel is compiled.");
        auto probe = GPULoader::probe(target, choose);
        if (!probe.loaded) {
            throw except::runtime_error("gpu::installer: \"" + target + "\" could not be loaded as a GPU backend, changes reverted. Error: " + probe.error);
        }

        uninstall(folder, previous);
        discard(toggle_file(folder)); // the GPU chosen for the old installation no longer applies

        // Recorded before the link is made, so an interrupted install can still be removed.
        write_record(record, entries);
        try {
            folder.create();
            fs::create_symlink(target, library_file(folder).path());
        } catch (const fs::filesystem_error& e) {
            discard_installation(folder, entries, record);
            throw except::runtime_error(
                "gpu::installer: could not link to \"" + target + "\": " + e.code().message() + "."
                #ifdef _WIN32
                    " Creating links on Windows needs developer mode or administrator rights."
                #endif
            );
        }
        write_settings(folder, target, probe.chosen ? probe.selected : "");
        installer::set_enabled(probe.chosen && probe.available); // only a GPU someone chose, since the first may be integrated graphics
        report("Linked the GPU backend to " + target, probe);
    }
}

io::File installer::settings_path() {
    return settings_file(folder());
}

std::vector<std::pair<std::string, std::string>> installer::settings() {
    std::vector<std::pair<std::string, std::string>> result;
    if (installed_library().empty()) {return result;}

    constexpr std::string_view whitespace = " \t\r";
    std::ifstream in(settings_file(folder()).path());
    for (std::string line; std::getline(in, line);) {
        const auto first = line.find_first_not_of(whitespace);
        if (first == std::string::npos || line[first] == '#') {continue;}
        line.erase(line.find_last_not_of(whitespace) + 1);

        const auto key_end = std::min(line.find_first_of(whitespace, first), line.size());
        const auto value_start = std::min(line.find_first_not_of(whitespace, key_end), line.size());
        result.emplace_back(line.substr(first, key_end - first), line.substr(value_start));
    }
    return result;
}

std::string installer::installed_source() {
    return setting(source_key);
}

std::string installer::installed_device() {
    return setting(device_key);
}

namespace {
    // The settings-file key of each tuning constant, and the member it sets: a whole number, or true or false.
    struct TuningKey {
        std::string_view name;
        std::int32_t abi::Tuning::* number = nullptr;
        bool abi::Tuning::* flag = nullptr;
    };
    constexpr std::array tuning_keys{
        TuningKey{.name="tile_columns", .number=&abi::Tuning::tile_columns},
        TuningKey{.name="tiles_per_compute_unit", .number=&abi::Tuning::tiles_per_compute_unit},
        TuningKey{.name="kernel_queues", .number=&abi::Tuning::kernel_queues},
        TuningKey{.name="histogram_replicas", .number=&abi::Tuning::histogram_replicas},
        TuningKey{.name="low_priority", .flag=&abi::Tuning::low_priority}
    };

    /**
     * @brief Set the constant @a key names in @a tuning to @a value.
     *
     * @return Why it was not set, or empty if it was. @a tuning is then unchanged.
     */
    std::string set_tuning(abi::Tuning& tuning, std::string_view key, std::string_view value) {
        // NOLINTNEXTLINE(readability-qualified-auto): a pointer only in libstdc++; MSVC's std::array iterator is a class
        const auto entry = std::ranges::find(tuning_keys, key, &TuningKey::name);
        if (entry == tuning_keys.end()) {return "there is no GPU setting called \"" + std::string(key) + "\"";}

        abi::Tuning changed = tuning;
        if (entry->number != nullptr) {
            std::int32_t number = 0;
            const auto [end, ec] = std::from_chars(value.data(), value.data() + value.size(), number);
            if (ec != std::errc{} || end != value.data() + value.size()) {return "\"" + std::string(value) + "\" is not a whole number";}
            changed.*entry->number = number;
        } else {
            if (value != "true" && value != "false") {return "\"" + std::string(value) + "\" is neither true nor false";}
            changed.*entry->flag = value == "true";
        }
        if (const char* error = abi::tuning_error(changed)) {return error;}
        tuning = changed;
        return {};
    }
}

abi::Tuning installer::tuning() {
    static std::unordered_set<std::string> warned; // e.g. "ausaxs gpu status" reads the tuning both to list it and to load the backend
    abi::Tuning result;
    for (const auto& [key, value] : settings()) {
        if (key == source_key || key == device_key) {continue;}
        if (auto error = set_tuning(result, key, value); !error.empty()) {
            auto message = "ignoring \"" + key + " " + value + "\" in " + settings_path().path() + ": " + error;
            if (warned.insert(message).second) {console::print_warning(message);}
        }
    }
    return result;
}

std::vector<std::string> installer::tuning_lines(const abi::Tuning& tuning) {
    constexpr abi::Tuning defaults;
    std::vector<std::string> lines;
    for (const auto& entry : tuning_keys) {
        if (entry.number != nullptr) {
            if (tuning.*entry.number == defaults.*entry.number) {continue;}
            lines.push_back(std::string(entry.name) + " " + std::to_string(tuning.*entry.number));
        } else {
            if (tuning.*entry.flag == defaults.*entry.flag) {continue;}
            lines.push_back(std::string(entry.name) + " " + (tuning.*entry.flag ? "true" : "false"));
        }
    }
    return lines;
}

void installer::install(const std::string& source, const GPULoader::DeviceChooser& choose) {
    if (io::File file(source); file.exists()) {
        auto library_extension = fs::path(GPULoader::library_name()).extension();
        if (fs::path(source).extension() == library_extension) {
            link_library(file, choose);
            return;
        }
        if (fs::path(source).extension() != ".zip") {
            throw except::runtime_error(
                "gpu::installer: \"" + source + "\" is neither a zip archive nor a shared library (" + library_extension.string() + ")"
            );
        }
    }

    #ifndef AUSAXS_GPU_DOWNLOADER
        throw except::runtime_error("gpu::installer: this build of AUSAXS cannot install GPU backends, since it was built without the downloader (GPU_DOWNLOADER=OFF)");
    #else
        io::Folder folder = installer::folder();
        io::File record = record_file(folder);
        std::vector<fs::path> previous = read_record(record);

        io::File zip(source);
        bool downloaded = false;
        if (!zip.exists()) {
            if (settings::general::offline) {throw except::runtime_error("gpu::installer: cannot download \"" + source + "\" in offline mode");}
            zip = io::File(folder.path() + ".download.zip");
            zip.directory().create();
            console::print_text("Downloading " + source);
            if (!net::download(source, zip, true)) {
                throw except::runtime_error(
                    "gpu::installer: could not download the GPU backend from \"" + source + "\"" +
                    (source == asset_url() ? 
                        ". No GPU backend has been released for this version of AUSAXS yet (release " + release_tag() + ")" : 
                        std::string()
                    )
                );
            }
            downloaded = true;
        }

        io::Folder staging = staging_folder(folder);
        std::vector<fs::path> entries;
        try {
            staging.remove(); // left behind by an interrupted install
            console::print_text("Unpacking into " + folder.path());
            extract(zip, staging);
            if (!library_file(staging).exists()) {
                throw except::runtime_error(
                    "gpu::installer: the archive does not contain " + std::string(GPULoader::library_name()) + "; it is not a GPU backend for this platform"
                );
            }
            entries = list_contents(staging);
            entries.emplace_back(settings_name);
            check_replaceable(folder, entries, previous);
        } catch (...) {
            discard(staging);
            if (downloaded) {discard(zip);}
            throw;
        }
        if (downloaded) {discard(zip);}

        // The new backend is tested where it will live, since a loaded library cannot be moved on Windows. That means the old installation
        // goes first, and a failed test leaves none at all.
        try {
            uninstall(folder, previous);
        } catch (...) {
            discard(staging);
            throw;
        }
        discard(toggle_file(folder)); // the GPU chosen for the old installation no longer applies

        // Recorded before anything is moved in, so an interrupted install can still be removed.
        write_record(record, entries);
        try {
            folder.create();
            for (const auto& entry : entries) {
                if (entry.has_parent_path() || entry == settings_name) {continue;}
                fs::rename(fs::path(staging.path())/entry, fs::path(folder.path())/entry);
            }
        } catch (const fs::filesystem_error& e) {
            discard(staging);
            throw except::runtime_error(
                "gpu::installer: could not move the backend into \"" + folder.path() + "\": " + e.code().message() +
                ". If an earlier installation left files of yours behind, move them elsewhere and try again."
            );
        }
        discard(staging);

        console::print_text("Testing the backend. This may take a few seconds while the kernel is compiled.");
        GPULoader::DeviceChooser keep_then_choose;
        if (choose) {
            keep_then_choose = [&] (const std::vector<std::string>& devices) {
                write_settings(folder, source, "");
                return choose(devices);
            };
        }
        auto probe = GPULoader::probe(library_file(folder).path(), keep_then_choose);
        if (!probe.loaded) {
            discard_installation(folder, entries, record);
            throw except::runtime_error(
                "gpu::installer: the GPU backend could not be loaded, and has been removed again: " + probe.error +
                "\nSee " + std::string(GPULoader::troubleshooting_url) + " for common fixes."
            );
        }
        write_settings(folder, source, probe.chosen ? probe.selected : "");
        set_enabled(probe.chosen && probe.available); // only a GPU someone chose, since the first may be integrated graphics
        report("Installed the GPU backend", probe);
    #endif
}

bool installer::select_device(const GPULoader::DeviceChooser& choose) {
    io::File library = installed_library();
    if (library.empty()) {return false;}
    std::string source = installed_source();

    console::print_text("Testing the installed backend. This may take a few seconds while the kernel is compiled.");
    auto probe = GPULoader::probe(library.path(), choose); // a throwing chooser leaves the installation as it was
    if (!probe.loaded) {
        console::print_text("The installed GPU backend cannot be used: " + probe.error);
        return false;
    }
    if (probe.chosen) { // otherwise the earlier choice stands
        // the tuning constants were chosen for the old device, so they only survive if it is chosen again
        if (probe.selected != installed_device()) {write_settings(folder(), source, probe.selected);} // empty if none was chosen
        set_enabled(probe.available);
    }
    report(probe.chosen ? "Chose the GPU" : "Tested the installed GPU backend", probe);
    return true;
}

bool installer::enabled() {
    return toggle_file(folder()).exists() && !installed_library().empty();
}

void installer::set_enabled(bool enable) {
    io::File toggle = toggle_file(folder());
    if (!enable) {
        if (toggle.exists()) {toggle.remove();}
        return;
    }
    if (installed_library().empty()) {throw except::runtime_error("gpu::installer: cannot turn the GPU on, since no GPU backend is installed");}
    if (installed_device().empty()) {
        throw except::runtime_error("gpu::installer: cannot turn the GPU on, since no GPU has been chosen; choose one with \"ausaxs gpu install\"");
    }
    toggle.create();
}

bool installer::remove() {
    io::Folder folder = installer::folder();
    io::File record = record_file(folder);
    discard(staging_folder(folder));
    discard(toggle_file(folder));
    if (!record.exists()) {
        if (remove_if_empty(folder)) {return false;}
        throw except::runtime_error(
            "gpu::installer: refusing to remove \"" + folder.path() + "\": there is no record of what was installed there (\"" + record.path() +
            "\"). Remove it by hand."
        );
    }

    uninstall(folder, read_record(record));
    record.remove();
    if (!remove_if_empty(folder)) {
        console::print_warning("Kept \"" + folder.path() + "\", since it holds files that were not part of the GPU backend.");
    }
    return true;
}
