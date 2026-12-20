// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#include <em/manager/ProteinManager.h>

#include <data/Molecule.h>
#include <em/detail/ImageStackBase.h>
#include <settings/EMSettings.h>
#include <settings/ExvSettings.h>
#include <settings/MoleculeSettings.h>
#include <utility/Axis.h>

#include <limits>

using namespace ausaxs;
using namespace ausaxs::em::managers;

ProteinManager::~ProteinManager() = default;

ProteinManager::ProteinManager(observer_ptr<const em::ImageStackBase> images) : images(images) {
    settings::exv::exv_method = settings::exv::ExvMethod::None; // the map voxels are point scatterers without any excluded volume
    settings::molecule::implicit_hydrogens = false;             // we don't know how many hydrogens are attached to dummy structures
    settings::hydrate::hydration_noise = 0;                     // a deterministic shell, so the chi2 landscape over the cutoff does not jitter
    double max = images->from_level(settings::em::alpha_levels->max);
    double min = images->from_level(settings::em::alpha_levels->min);
    Axis axis(min, max, settings::em::charge_levels);
    ProteinManager::set_charge_levels(axis.as_vector());
}

double ProteinManager::get_volume_grid() const {
    const auto* protein = get_protein();
    assert(protein != nullptr && "ProteinManager::get_volume_grid: protein is null");
    return protein->get_volume_grid();
}

double ProteinManager::get_excluded_volume_mass() const {
    const auto* protein = get_protein();
    assert(protein != nullptr && "ProteinManager::get_excluded_volume_mass: protein is null");
    return protein->get_excluded_volume_mass();
}    

std::vector<double> ProteinManager::get_charge_levels() const noexcept {
    return charge_levels;
}

void ProteinManager::set_charge_levels(const std::vector<double>& levels) noexcept {
    // the last bin contains every atom, whatever the units of the map
    charge_levels = levels;
    charge_levels.push_back(std::numeric_limits<double>::max());
}