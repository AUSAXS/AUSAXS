// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#pragma once

#include <gpu/GPUBackendABI.h>
#include <gpu/GPULoader.h>
#include <io/File.h>

#include <string>
#include <utility>
#include <vector>

/**
 * @brief Downloading and installing a prebuilt GPU backend.
 *
 * Backends are published as one zip per platform on the AUSAXS-GPU releases page, in the release for their ABI version (see release_tag()),
 * each holding the backend and the AdaptiveCpp runtime it needs. An installation is unpacked into the gpu/ subfolder of the cache (settings::general::helper::gpu_folder), and marked complete only
 * once it has been loaded successfully, so the loader never picks up a half-written or broken one. Every path it unpacks is recorded beside
 * that folder, and only recorded paths are ever replaced or deleted, so anything else in the folder is left alone. The installation's own
 * settings, and any tuning constants for the backend, are kept in a settings file beside it; see settings().
 *
 * Unpacking needs miniz. Builds without it (GPU_DOWNLOADER=OFF) can still report on, link to, and remove an installation, but not unpack one.
 */
namespace ausaxs::gpu::installer {
    /**
     * @brief Whether this build can download and install a backend.
     */
    bool supported();

    /**
     * @brief Name of the release asset for this platform, or empty if no prebuilt backend exists for it.
     */
    std::string asset_name();

    /**
     * @brief URL of the release asset for this platform, from the release for the ABI version this library was built with.
     */
    std::string asset_url();

    /**
     * @brief Tag of the release on the AUSAXS-GPU releases page holding the backends this library can load: "abi-<version>".
     *
     * Each ABI version has a release of its own, so a new backend never replaces one an existing version of AUSAXS depends on. A backend
     * rebuilt without changing the ABI replaces the assets of its release.
     */
    std::string release_tag();

    /**
     * @brief The folder a backend is installed to.
     */
    io::Folder folder();

    /**
     * @brief The installed backend library, or empty if there is no complete installation.
     */
    io::File installed_library();

    /**
     * @brief The settings of a complete installation in file order, or none if there is none.
     *
     * They are kept in settings.txt in the install folder, one per line as a key, whitespace, and the rest of the line as the value; blank
     * lines and lines starting with '#' are skipped. "source" and "device" belong to the installation (see installed_source() and
     * installed_device()). Every other key sets one of the tuning constants the chosen GPU is run with (see tuning()).
     *
     * The file also marks the installation complete. Installing a backend, or choosing a different GPU, rewrites it without the tuning
     * constants, since they were chosen for the backend and GPU being replaced.
     */
    std::vector<std::pair<std::string, std::string>> settings();

    /**
     * @brief Where the settings of an installation are kept, whether or not there is one.
     */
    io::File settings_path();

    /**
     * @brief Where the installed backend came from, or empty if there is no complete installation.
     */
    std::string installed_source();

    /**
     * @brief Identifier of the GPU chosen during the installation, or empty if there is no complete installation, or it found no GPU to choose.
     */
    std::string installed_device();

    /**
     * @brief The tuning constants the chosen GPU is run with: those set in the settings file, and the defaults for the rest.
     *
     * Each is set by a line with the name of its abi::Tuning member as the key and a whole number as the value, e.g. "histogram_replicas 8",
     * except low_priority, which takes true or false. A line with any other key, or with a value abi::tuning_error() rejects, is skipped
     * with a warning naming the file, given once per run, so the result is always valid.
     */
    abi::Tuning tuning();

    /**
     * @brief The settings-file lines that set @a tuning, leaving out the constants at their defaults.
     */
    std::vector<std::string> tuning_lines(const abi::Tuning& tuning);

    /**
     * @brief Download and install a backend, or link to a local one, replacing any existing installation.
     *
     * The backend is test-loaded before the installation is marked complete. A backend that loads but finds no device is still installed, since it may be 
     * installed on one machine and used on another, e.g. a login and a compute node. If it finds a GPU, the one tested is recorded as the one to use from 
     * then on.
     *
     * @param source A URL, the path of an already downloaded zip, or the path of a shared library to link to.
     * @param choose Asked to pick a GPU whenever the backend finds one. 
     * @throws except::runtime_error if the backend could not be installed, or the folder holds something that is not from an earlier installation.
     */
    void install(const std::string& source, const GPULoader::DeviceChooser& choose = {});

    /**
     * @brief Choose the GPU the installed backend uses, testing it like install() does.
     *
     * @param choose As for install().
     * @return False, with nothing changed, if there is no installation or it cannot be loaded.
     */
    bool select_device(const GPULoader::DeviceChooser& choose = {});

    /**
     * @brief Whether the GPU is used by default, i.e. a backend is installed and the GPU has not been turned off with set_enabled(false).
     */
    bool enabled();

    /**
     * @brief Turn the default use of the GPU on or off. Only a file in the cache is changed, never the installation.
     *
     * @throws except::runtime_error if turning it on while no backend is installed, or no GPU has been chosen for it.
     */
    void set_enabled(bool enable);

    /**
     * @brief Remove an installed backend.
     *
     * Only the recorded paths are deleted. The folder itself is deleted only if nothing else is left in it.
     *
     * @return False if there was nothing to remove.
     * @throws except::runtime_error if the folder exists but there is no record of an installation, or a recorded path could not be deleted.
     */
    bool remove();
}
