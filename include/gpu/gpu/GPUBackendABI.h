// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#pragma once

#include <cstdint>
#include <type_traits>

#ifdef _WIN32
    #define EXPORT_GPU __declspec(dllexport)
#else
    #define EXPORT_GPU 
#endif

/**
 * @brief The ABI between the library and a GPU backend.
 *
 * Backends are compiled separately (e.g. AdaptiveCpp for SYCL) and loaded via dlsym, so:
 * - everything has C linkage, only fixed-width trivially copyable types cross,
 * - nothing may throw (undefined across this boundary),
 * - nothing may be a template (a separate compile can't instantiate one),
 * - all memory is owned by the caller.
 */
namespace ausaxs::gpu::abi {
    extern "C" {
        constexpr std::int32_t version = 6; // ABI version, used to verify the backend is valid at link time. 
        constexpr const char* host_api = "host"; // The <api> name of the host device in the DeviceChooser. 

        /**
         * @brief Status returned by the run functions.
         */
        enum Status : std::int32_t {
            ok = 0,
            no_device = 1,      // no usable device is present
            out_of_memory = 2,  // the device could not provide the buffers the jobs need
            kernel_failed = 3,  // the device rejected or failed to complete the work
            invalid_input = 4   // the jobs are malformed, e.g. a null coordinate pointer
        };

        /**
         * @brief One queued correlation.
         *
         * The coordinates are read as tightly packed [x, y, z, w] floats. They must stay alive and unchanged until finish() returns.
         * A backend may recognise a set by its address for the rest of the calculation and upload it only once, so jobs sharing a set
         * should share the pointer.
         */
        struct Job {
            const float* a1;        // first coordinate set
            const float* a2;        // second coordinate set, or nullptr for a self-correlation
            std::uint32_t n1, n2;   // number of atoms in each set; n2 is ignored for self-correlations
            std::uint32_t scaling;  // factor applied as-is to every visited pair; 2 counts each unordered pair once in either order
            std::uint32_t slot;     // index of the output histogram this job accumulates into
        };
        static_assert(std::is_trivial_v<Job>, "Job must be trivial for ABI compatibility.");
        static_assert(std::is_standard_layout_v<Job>, "Job must be standard layout for ABI compatibility.");

        /**
         * @brief POD struct for a weighted histogram bin.
         */ 
        struct WeightedBin {
            double value;           // sum of the pair weights
            double center;          // sum of the pair weights times their distances
        };
        static_assert(std::is_trivial_v<WeightedBin>, "WeightedBin must be trivial for ABI compatibility.");
        static_assert(std::is_standard_layout_v<WeightedBin>, "WeightedBin must be standard layout for ABI compatibility.");

        // The largest valid Tuning::tile_columns.
        constexpr std::int32_t max_tile_columns = 1024;

        /**
         * @brief The constants that trade throughput for the responsiveness of a display driven by the same GPU, passed to select_device().
         *
         * The defaults were chosen on a GPU that also drives a desktop, where they keep it usable through long calculations at little cost in
         * throughput. A calibration may set them per device. A backend that has no use for one ignores it. See tuning_error() for the
         * values that are valid.
         */
        struct Tuning {
            /**
             * @brief Atoms of the second range streamed through one tile, i.e. how long one workgroup runs.
             *
             * The display only gets a compute unit back once a workgroup on it finishes, so this bounds how long it may have to wait.
             * Shorter tiles flush their local histogram more often, which is what they cost. A power of two of at most max_tile_columns,
             * so that it divides the rows of a tile.
             */
            std::int32_t tile_columns = 512;

            /**
             * @brief Tiles per compute unit in a single kernel launch; at least 1.
             *
             * A launch is then about this many tiles per compute unit: tens of milliseconds on a dedicated GPU, well within any watchdog, while
             * the launch overhead of a few microseconds stays negligible.
             */
            std::int32_t tiles_per_compute_unit = 16;

            /**
             * @brief How many in-order queues the launches alternate between; at least 1.
             *
             * A single queue leaves the device partly idle while each launch drains, which costs throughput but also leaves the display
             * more room. Two let one launch fill in behind the other.
             */
            std::int32_t kernel_queues = 2;

            /**
             * @brief How many copies of each output histogram the workgroups spread their global adds over; at least 1.
             *
             * The workgroups otherwise contend for the same bins, and f64 atomics are compare-and-swap loops on many devices. Costs this
             * many times the histogram memory.
             */
            std::int32_t histogram_replicas = 16;

            // Whether the kernels run at the lowest priority the device offers, so other work on the GPU, e.g. the desktop, goes first.
            bool low_priority = true;
        };
        static_assert(std::is_trivially_copyable_v<Tuning>, "Tuning must be trivially copyable for ABI compatibility.");
        static_assert(std::is_standard_layout_v<Tuning>, "Tuning must be standard layout for ABI compatibility.");

        /**
         * @brief The version of this interface the backend was compiled against.
         */
        using abi_version_fn = std::int32_t (*)();

        /**
         * @brief Whether a usable device is present. Never fails.
         */
        using available_fn = bool (*)();

        /**
         * @brief Name of the device the kernels run on, or "none" if there is no usable device.
         */
        using device_name_fn = const char* (*)();

        /**
         * @brief A message describing the most recent failure on the calling thread.
         *        Valid until the next call into the backend on that thread. Never null.
         */
        using last_error_fn = const char* (*)();

        /**
         * @brief Number of devices the backend can run on. Never fails; 0 if there are none, or they could not be listed.
         *
         * The list is ranked so that dedicated GPUs tend to come first: devices reached through a vendor's own compute API (CUDA, HIP)
         * precede those reached through OpenCL, where integrated GPUs live. The ranking is only a guess, since a backend cannot ask whether
         * a GPU is integrated; it is meant as a default for the user to override.
         *
         * A backend that can also run its kernels on the host CPU lists that device last, with host_api as its <api>. It exists to test
         * the backend on machines without a GPU, and is never used unless chosen with select_device; the library hides it from users.
         */
        using device_count_fn = std::int32_t (*)();

        /**
         * @brief Stable identifier of the device at @a index in the ranked list, formatted as "<api>: <device name>", e.g. "cuda: NVIDIA
         *        GeForce RTX 3050". Identical devices on the same API are told apart by a " #<n>" suffix on all but the first. 
         *        Suitable for showing to the user and for storing; valid for the lifetime of the process. Null if @a index is out of range.
         */
        using device_id_fn = const char* (*)(std::int32_t index);

        /**
         * @brief Choose the device every later call runs on, by its identifier from device_id(), and the tuning constants to run it with.
         *        Must be called before anything that uses a device, i.e. available(), device_name() or begin(). Without it, the first device
         *        in the ranked list is used with the default Tuning, unless that is the host device, in which case there is no usable device.
         *
         * @param id The device's identifier.
         * @param tuning The constants to run it with, or nullptr for the defaults. Copied, so it need not outlive the call.
         *
         * @return ok, or invalid_input if no device has that identifier, the tuning is not valid (see tuning_error()), or a different device
         *         or different tuning is already in use. Nothing changes then, and last_error() says why.
         */
        using select_device_fn = Status (*)(const char* id, const Tuning* tuning);

        /**
         * @brief Start a calculation, discarding anything left from a previous one.
         *
         * @param bin_count Number of bins per histogram. Distances beyond the last bin are discarded.
         * @param inv_width Inverse bin width; the bin of a distance d is round(inv_width*d).
         * @param weighted Whether the bins carry a weight-summed distance as well as a value.
         *
         * @return ok, or the reason the calculation could not be started. Never throws.
         */
        using begin_fn = Status (*)(std::int32_t bin_count, float inv_width, bool weighted);

        /**
         * @brief Queue correlations for evaluation. Returns without waiting for them.
         *        May be called any number of times between begin() and finish(). Jobs sharing a slot accumulate into the same histogram.
         *
         * @param jobs,n_jobs The correlations to evaluate. Their coordinates must stay alive until finish() returns.
         *
         * @return ok, or the reason the work could not be queued.
         */
        using submit_fn = Status (*)(const Job* jobs, std::int32_t n_jobs);

        /**
         * @brief Wait for everything submitted since begin() and read the histograms back.
         *        Only the slots that were actually submitted for hold a result. 
         *
         * @param n_slots Number of output histograms. 
         * @param out Caller-allocated output of n_slots*bin_count entries. Overwritten, not accumulated into.
         *
         * @return ok, or the reason the work could not be completed. Must match the @a weighted passed to begin(), or invalid_input is returned. Never throws.
         */
        using finish_unweighted_fn = Status (*)(std::int32_t n_slots, double* out);
        using finish_weighted_fn = Status (*)(std::int32_t n_slots, WeightedBin* out); //< @copydoc finish_unweighted_fn

        /**
         * @brief The entry points a backend must export.
         */
        EXPORT_GPU std::int32_t ausaxs_gpu_abi_version();
        EXPORT_GPU bool ausaxs_gpu_available();
        EXPORT_GPU const char* ausaxs_gpu_device_name();
        EXPORT_GPU const char* ausaxs_gpu_last_error();
        EXPORT_GPU std::int32_t ausaxs_gpu_device_count();
        EXPORT_GPU const char* ausaxs_gpu_device_id(std::int32_t index);
        EXPORT_GPU Status ausaxs_gpu_select_device(const char* id, const Tuning* tuning);
        EXPORT_GPU Status ausaxs_gpu_begin(std::int32_t bin_count, float inv_width, bool weighted);
        EXPORT_GPU Status ausaxs_gpu_submit(const Job* jobs, std::int32_t n_jobs);
        EXPORT_GPU Status ausaxs_gpu_finish_unweighted(std::int32_t n_slots, double* out);
        EXPORT_GPU Status ausaxs_gpu_finish_weighted(std::int32_t n_slots, WeightedBin* out);

        // The symbol names the loader resolves, kept beside the declarations they must match.
        constexpr const char* symbol_abi_version       = "ausaxs_gpu_abi_version";
        constexpr const char* symbol_available         = "ausaxs_gpu_available";
        constexpr const char* symbol_device_name       = "ausaxs_gpu_device_name";
        constexpr const char* symbol_last_error        = "ausaxs_gpu_last_error";
        constexpr const char* symbol_device_count      = "ausaxs_gpu_device_count";
        constexpr const char* symbol_device_id         = "ausaxs_gpu_device_id";
        constexpr const char* symbol_select_device     = "ausaxs_gpu_select_device";
        constexpr const char* symbol_begin             = "ausaxs_gpu_begin";
        constexpr const char* symbol_submit            = "ausaxs_gpu_submit";
        constexpr const char* symbol_finish_unweighted = "ausaxs_gpu_finish_unweighted";
        constexpr const char* symbol_finish_weighted   = "ausaxs_gpu_finish_weighted";
    }

    // sanity checks that the backend's symbols match the expected types
    static_assert(std::is_same_v<decltype(&ausaxs_gpu_abi_version), abi_version_fn>);
    static_assert(std::is_same_v<decltype(&ausaxs_gpu_available), available_fn>);
    static_assert(std::is_same_v<decltype(&ausaxs_gpu_device_name), device_name_fn>);
    static_assert(std::is_same_v<decltype(&ausaxs_gpu_last_error), last_error_fn>);
    static_assert(std::is_same_v<decltype(&ausaxs_gpu_device_count), device_count_fn>);
    static_assert(std::is_same_v<decltype(&ausaxs_gpu_device_id), device_id_fn>);
    static_assert(std::is_same_v<decltype(&ausaxs_gpu_select_device), select_device_fn>);
    static_assert(std::is_same_v<decltype(&ausaxs_gpu_begin), begin_fn>);
    static_assert(std::is_same_v<decltype(&ausaxs_gpu_submit), submit_fn>);
    static_assert(std::is_same_v<decltype(&ausaxs_gpu_finish_unweighted), finish_unweighted_fn>);
    static_assert(std::is_same_v<decltype(&ausaxs_gpu_finish_weighted), finish_weighted_fn>);

    // Compiled into both sides rather than exported, so they agree on which Tuning is valid without a call across the boundary.

    /**
     * @brief Why @a tuning is not valid, or nullptr if it is.
     */
    constexpr const char* tuning_error(const Tuning& tuning) {
        static_assert(max_tile_columns == 1024, "update the message below");
        const auto t = tuning.tile_columns;
        if (t < 1 || max_tile_columns < t || (t & (t - 1)) != 0) {return "tile_columns must be a power of two of at most 1024";}
        if (tuning.tiles_per_compute_unit < 1) {return "tiles_per_compute_unit must be at least 1";}
        if (tuning.kernel_queues < 1) {return "kernel_queues must be at least 1";}
        if (tuning.histogram_replicas < 1) {return "histogram_replicas must be at least 1";}
        return nullptr;
    }

    constexpr bool operator==(const Tuning& a, const Tuning& b) {
        return
            a.tile_columns == b.tile_columns && a.tiles_per_compute_unit == b.tiles_per_compute_unit && a.kernel_queues == b.kernel_queues &&
            a.histogram_replicas == b.histogram_replicas && a.low_priority == b.low_priority;
    }
    static_assert(tuning_error(Tuning{}) == nullptr, "the default Tuning must be valid");
}
