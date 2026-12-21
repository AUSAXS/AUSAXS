// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#pragma once

#include <settings/ExportMacro.h>
#include <settings/SettingsHelper.h>

namespace ausaxs::settings {
    // Internal data variables for signalling state. 
    // Do not manually modify these in your scripts or bad things will happen. 
    struct EXPORT internal_state {
        static double inv_bin_width;        // The inverse of the bin width for the distance histogram.
        static Setting<bool> prefer_partial_manager;        // Whether to prefer a partial histogram manager if one is available for the chosen excluded volume method.
        static Setting<bool> allow_decorrelate_atom_order;  // Whether the distance calculators may permute the atom order before accumulating a histogram.
        static Setting<bool> gpu_expose_cpu;                // Whether to offer the GPU backend's host CPU device as a GPU, for testing the backend without one.
        static Setting<bool> suggest_rebinning;             // Whether reading a large measurement suggests rebinning it. Off where rebinning would destroy the data, e.g. for diffraction patterns.
        static double solvent_density();    // The solvent density of the active probe, in its units. Derived from the settings::scattering values on every call.
        static unsigned int scattering_weights_version; // Bumped whenever the probe or solvent changes, so a molecule can tell that its weights are stale. Never reset.

        /**
         * @brief Restore the flags above to their defaults. Called by settings::reset().
         */
        static void reset();
    };
}
