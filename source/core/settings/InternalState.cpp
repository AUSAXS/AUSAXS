// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#include <settings/InternalState.h>

#include <constants/ConstantsAxes.h>
#include <settings/ScatteringSettings.h>

#include <cassert>
#include <utility>

using namespace ausaxs::settings;

double internal_state::inv_bin_width = 1./constants::axes::d_axis.width();
Setting<bool> internal_state::prefer_partial_manager{false};
Setting<bool> internal_state::allow_decorrelate_atom_order{true};
Setting<bool> internal_state::gpu_expose_cpu{false};
Setting<bool> internal_state::suggest_rebinning{true};
unsigned int internal_state::scattering_weights_version = 0;

void internal_state::reset() {
    prefer_partial_manager.reset();
    allow_decorrelate_atom_order.reset();
    gpu_expose_cpu.reset();
    suggest_rebinning.reset();
}

double internal_state::solvent_density() {
    using Radiation = scattering::Radiation;
    switch (scattering::radiation.value) {
        case Radiation::XRay:    return scattering::xray::solvent_density.value;
        case Radiation::Neutron: return scattering::neutron::solvent_density.value;
        default:
            assert(false && "settings::internal_state::solvent_density: Unknown radiation type.");
            std::unreachable();
    }
}
