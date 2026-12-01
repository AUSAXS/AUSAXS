// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#include <hydrate/generation/AxesHydration.h>

#include <data/Molecule.h>
#include <grid/Grid.h>
#include <grid/detail/GridMember.h>
#include <settings/MoleculeSettings.h>

#include <cassert>

using namespace ausaxs;

hydrate::AxesHydration::AxesHydration(observer_ptr<data::Molecule> protein) : GridBasedHydration(protein) {
    AxesHydration::initialize();
}

hydrate::AxesHydration::AxesHydration(observer_ptr<data::Molecule> protein, std::unique_ptr<CullingStrategy> culling_strategy) : GridBasedHydration(protein, std::move(culling_strategy)) {
    AxesHydration::initialize();
}

hydrate::AxesHydration::~AxesHydration() = default;

void hydrate::AxesHydration::initialize() {
    hydrate::GridBasedHydration::initialize();
}

std::span<grid::GridMember<data::Water>> hydrate::AxesHydration::generate_explicit_hydration(std::span<grid::GridMember<data::AtomFF>> atoms) {
    assert(protein != nullptr && "AxesHydration::generate_explicit_hydration: protein is nullptr.");
    auto* grid = protein->get_grid();
    assert(grid != nullptr && "AxesHydration::generate_explicit_hydration: grid is nullptr.");

    grid::detail::GridObj& gref = grid->grid;
    auto bins = grid->get_bins();

    // short lambda to actually place the generated water molecules
    auto add_loc = [&] (const Vector3<double>& exact_loc) {
        data::Water a(exact_loc);
        grid::GridMember<data::Water> gm = grid->add(std::move(a), true);
    };

    // loop over the location of all member atoms
    int water_start = static_cast<int>(grid->w_members.size());
    double rh = grid->get_hydration_radius() + settings::hydrate::shell_correction;
    for (const auto& atom : atoms) {
        double r_eff_real = grid->get_atomic_radius(atom.get_atom_type()) + rh; // the effective bin radius
        // int r_eff_bin = std::round(r_eff_real)/grid->get_width(); // the effective bin radius in bins

        const auto& coords_abs = atom.get_atom().coordinates();
        auto [x, y, z] = atom.get_bin_loc();

        // we define a small box of size [i-rh, i+rh][j-rh, j+rh][z-rh, z+rh]
        auto bin_min = grid->to_bins(coords_abs - r_eff_real);
        auto bin_max = grid->to_bins(coords_abs + r_eff_real);
        auto in_range = [&bins] (int bin, int axis) {return 0 <= bin && bin < bins[axis];};

        // check collisions for x ± r_eff
        if (in_range(bin_min.x(), 0) && gref.is_only_empty_or_volume(bin_min.x(), y, z)) {
            Vector3 exact_loc = coords_abs;
            exact_loc.x() -= r_eff_real;
            add_loc(exact_loc);
        }
        if (in_range(bin_max.x(), 0) && gref.is_only_empty_or_volume(bin_max.x(), y, z)) {
            Vector3 exact_loc = coords_abs;
            exact_loc.x() += r_eff_real;
            add_loc(exact_loc);
        }

        // check collisions for y ± r_eff
        if (in_range(bin_min.y(), 1) && gref.is_only_empty_or_volume(x, bin_min.y(), z)) {
            Vector3 exact_loc = coords_abs;
            exact_loc.y() -= r_eff_real;
            add_loc(exact_loc);
        }

        if (in_range(bin_max.y(), 1) && gref.is_only_empty_or_volume(x, bin_max.y(), z)) {
            Vector3 exact_loc = coords_abs;
            exact_loc.y() += r_eff_real;
            add_loc(exact_loc);
        }

        // check collisions for z ± r_eff
        if (in_range(bin_min.z(), 2) && gref.is_only_empty_or_volume(x, y, bin_min.z())) {
            Vector3 exact_loc = coords_abs;
            exact_loc.z() -= r_eff_real;
            add_loc(std::move(exact_loc));
        }

        if (in_range(bin_max.z(), 2) && gref.is_only_empty_or_volume(x, y, bin_max.z())) {
            Vector3 exact_loc = coords_abs;
            exact_loc.z() += r_eff_real;
            add_loc(std::move(exact_loc));
        }
    }
    return {grid->w_members.begin() + water_start, grid->w_members.end()};
}
