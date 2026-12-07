// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#include <utility/Download.h>

#include <io/File.h>
#include <settings/GeneralSettings.h>
#include <utility/Console.h>

#ifndef __EMSCRIPTEN__
    #include <utility/Curl.h>
#endif

#include <filesystem>

using namespace ausaxs;

namespace {
    net::download_handler handler = nullptr;

    // the handler writes to a temporary name, which is only moved into place once it succeeded, as libcurl does
    bool download_with_handler(const std::string& url, const io::File& path) {
        io::File partial = path.append(".part");
        if (partial.exists()) {partial.remove();}
        bool success = handler(url.c_str(), partial.path().c_str());
        if (!success || !partial.exists()) {
            if (partial.exists()) {partial.remove();}
            console::print_warning("net::download: Failed to download \"" + url + "\".");
            return false;
        }

        try {
            partial.rename(path.stem());
        } catch (const std::filesystem::filesystem_error& e) {
            console::print_warning("net::download: Failed to move the download into place at \"" + path.path() + "\": " + e.code().message());
            partial.remove();
            return false;
        }
        if (settings::general::verbose) {console::print_success("Successfully downloaded " + url + " to " + path.str());}
        return true;
    }
}

bool net::download(const std::string& url, const io::File& path, bool show_progress) {
    if (settings::general::offline) {
        console::print_warning("net::download: Offline mode is enabled. Skipping download of \"" + url + "\".");
        return false;
    }
    if (handler != nullptr) {return download_with_handler(url, path);}

    #ifdef __EMSCRIPTEN__
        (void)show_progress;
        console::print_warning("net::download: Downloads are unavailable in this WebAssembly build: \"" + url + "\".");
        return false;
    #else
        return curl::download(url, path, show_progress);
    #endif
}

void net::set_download_handler(download_handler new_handler) noexcept {
    handler = new_handler;
}
