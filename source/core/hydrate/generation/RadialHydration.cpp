// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#include <hydrate/generation/RadialHydration.h>

#include <container/Container3D.h>
#include <data/Molecule.h>
#include <grid/Grid.h>
#include <grid/detail/GridMember.h>
#include <settings/GridSettings.h>
#include <settings/MoleculeSettings.h>
#include <utility/Random.h>

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <numbers>

using namespace ausaxs;

std::function<Vector3<double>()> hydrate::RadialHydration::noise_generator = [] () {
    return Vector3<double>(random::gaussian(0, 0.75), random::gaussian(0, 0.75), random::gaussian(0, 0.75));
};

hydrate::RadialHydration::RadialHydration(observer_ptr<data::Molecule> protein) : GridBasedHydration(protein) {
    RadialHydration::initialize();
    prepare_rotations();
}

hydrate::RadialHydration::RadialHydration(observer_ptr<data::Molecule> protein, std::unique_ptr<CullingStrategy> culling_strategy) : GridBasedHydration(protein, std::move(culling_strategy)) {
    RadialHydration::initialize();
    prepare_rotations();
}

hydrate::RadialHydration::~RadialHydration() = default;

void hydrate::RadialHydration::initialize() {
    hydrate::GridBasedHydration::initialize();
}

void hydrate::RadialHydration::set_noise_generator(std::function<Vector3<double>()>&& noise_function) {
    noise_generator = std::move(noise_function);
}

namespace {
    /**
     * @brief The cells near a set of atoms where no water can be placed. Waters only fill more cells, so a rejected cell is never retried.
     */
    class RejectedCells {
        public:
            RejectedCells(std::span<const grid::GridMember<data::AtomFF>> atoms, int margin) {
                if (atoms.empty()) {return;}
                min = atoms.front().get_bin_loc();
                auto max = min;
                for (const auto& atom : atoms) {
                    for (int i = 0; i < 3; ++i) {
                        min[i] = std::min(min[i], atom.get_bin_loc()[i]);
                        max[i] = std::max(max[i], atom.get_bin_loc()[i]);
                    }
                }
                min -= Vector3<int>(margin, margin, margin);
                max += Vector3<int>(margin + 1, margin + 1, margin + 1);
                cells = container::Container3D<uint8_t>(max.x() - min.x(), max.y() - min.y(), max.z() - min.z(), 0);
            }

            bool contains(const Vector3<int>& bin) const {
                auto v = bin - min;
                return is_tracked(v) && cells(v.x(), v.y(), v.z()) != 0;
            }

            void add(const Vector3<int>& bin) {
                auto v = bin - min;
                if (is_tracked(v)) {cells(v.x(), v.y(), v.z()) = 1;}
            }

        private:
            Vector3<int> min;
            container::Container3D<uint8_t> cells;

            bool is_tracked(const Vector3<int>& v) const {
                return 0 <= v.x() && v.x() < cells.size_x() && 0 <= v.y() && v.y() < cells.size_y() && 0 <= v.z() && v.z() < cells.size_z();
            }
    };
}

std::span<grid::GridMember<data::Water>> hydrate::RadialHydration::generate_explicit_hydration(std::span<grid::GridMember<data::AtomFF>> atoms) {
    assert(protein != nullptr && "RadialHydration::generate_explicit_hydration: protein is nullptr.");
    auto* grid = protein->get_grid();
    assert(grid != nullptr && "RadialHydration::generate_explicit_hydration: grid is nullptr.");

    // we define a helper lambda
    auto add_loc = [&] (Vector3<double> exact_loc) {
        data::Water a(exact_loc);
        grid::GridMember<data::Water> gm = grid->add(std::move(a), true);
    };

    double rh = grid->get_hydration_radius() + settings::hydrate::shell_correction;
    int water_start = static_cast<int>(grid->w_members.size());
    RejectedCells rejected(atoms, static_cast<int>(std::ceil(6/grid::Grid::get_width()))); // most candidates are within 6 Å of their atom
    for (const auto& atom : atoms) {
        const auto& coords_abs = atom.get_atom().coordinates();
        double ra = grid->get_atomic_radius(atom.get_atom_type());
        double reff = ra + rh;
    
        for (const auto& rot_loc : rot_locs) {
            Vector3<double> exact_loc = coords_abs + rot_loc*reff + noise_generator();
            auto bins = grid->to_bins(exact_loc);
            if (!grid->is_valid_bin(bins) || rejected.contains(bins)) {continue;}

            if (grid->grid.is_only_empty_or_volume(bins.x(), bins.y(), bins.z()) && collision_check(bins)) {
                add_loc(exact_loc);
            } else {
                rejected.add(bins);
            }
        }
    }
    return {grid->w_members.begin() + water_start, grid->w_members.end()};
}

void hydrate::RadialHydration::prepare_rotations(int divisions) {
    auto* grid = protein->get_grid();
    double width = grid::Grid::get_width();

    std::vector<std::pair<bool, Vector3<int>>> bins_1rh;
    std::vector<Vector3<int>> bins_3rh;
    std::vector<Vector3<int>> bins_5rh;
    std::vector<Vector3<double>> locs;
    double ang = 2*std::numbers::pi/divisions;

    // we generate one octant of a sphere, and then reflect it to generate the rest
    // we do this to ensure the sphere is symmetric. If we simply generate it all at once, floating-point errors moves some of the bins around
    std::vector<Vector3<double>> sphere;
    for (double theta = 0; theta <= std::numbers::pi*0.5; theta+=ang) {
        for (double phi = 0; phi <= std::numbers::pi*0.5; phi+=ang) {
            double x = std::cos(phi)*std::sin(theta);
            double y = std::sin(phi)*std::sin(theta);
            double z = std::cos(theta);
            sphere.emplace_back( x,  y,  z);
            sphere.emplace_back(-x,  y,  z);
            sphere.emplace_back( x, -y,  z);
            sphere.emplace_back(-x, -y,  z);
            sphere.emplace_back( x,  y, -z);
            sphere.emplace_back(-x,  y, -z);
            sphere.emplace_back( x, -y, -z);
            sphere.emplace_back(-x, -y, -z);
        }
    }

    // remove duplicates
    std::vector<Vector3<double>> rots;
    for (auto& p : sphere) {
        bool present = false;
        for (int i = 0; i < 3; i++) { // fix the easy floating point errors
            if (std::abs(p[i]) < 1e-5) {p[i] = 0;}
        }
        for (const auto& r : rots) { // go through all rotations and try to find a duplicate entry
            if (r.distance(p) < 1e-5) {
                present = true;
                break;
            }
        }
        if (!present) { // if the element was not already present
            rots.emplace_back(p); // add it
        }
    }

    double rh = grid->get_hydration_radius() + settings::hydrate::shell_correction;

    // convert an offset in Ångström to the nearest whole number of bins. The division must happen *before* the
    // rounding, or the probe distances are quantized in Ångström and then shrunk by the width a second time.
    auto to_bin_offset = [width] (const Vector3<double>& rot, double r) {
        return Vector3<int>(
            static_cast<int>(std::round(r*rot.x()/width)), 
            static_cast<int>(std::round(r*rot.y()/width)), 
            static_cast<int>(std::round(r*rot.z()/width))
        );
    };

    // the innermost probe shell has to stay resolvable. Once the bins are wider than rh itself, round() collapses
    // most of the direction vectors onto the zero offset, which samples the candidate's own bin - already known to
    // be empty when collision_check is called - so the shell stops rejecting anything. Push it out to one bin instead.
    double r1 = std::max(rh, width);

    for (const auto& rot : rots) {
        bins_1rh.emplace_back(true, to_bin_offset(rot, r1));
        bins_3rh.emplace_back(to_bin_offset(rot, 3*rh));
        bins_5rh.emplace_back(to_bin_offset(rot, 5*rh));
        locs.emplace_back(rot);
    }

    // even at r1, two directions can round onto the same 1rh bin. Both probe the same grid cell, so counting both
    // toward the rejection quota would let a single occupied cell veto a candidate twice - a width-dependent bias,
    // since there are no such collisions at the default width. Mark the later one of each pair.
    for (int i = 0; i < static_cast<int>(bins_1rh.size()); ++i) {
        for (int j = 0; j < i; ++j) {
            if (bins_1rh[i].second == bins_1rh[j].second) {bins_1rh[i].first = false; break;}
        }
    }

    // set the member vectors
    rot_bins_1rh = std::move(bins_1rh);
    rot_bins_3rh = std::move(bins_3rh);
    rot_bins_5rh = std::move(bins_5rh);
    rot_locs = std::move(locs);
}

bool hydrate::RadialHydration::collision_check(const Vector3<int>& loc) const {
    auto* grid = protein->get_grid();
    grid::detail::GridObj& gref = grid->grid;
    auto bins = grid->get_bins();
    int score = 0;

    // check if a location is out-of-bounds
    auto is_out_of_bounds = [&bins] (Vector3<int> v) {
        if (v.x() < 0 || bins.x() <= v.x() ) {return true;}
        if (v.y() < 0 || bins.y() <= v.y() ) {return true;}
        if (v.z() < 0 || bins.z() <= v.z() ) {return true;}
        return false;
    };

    int inside_1rh = 0;
    for (int i = 0; i < static_cast<int>(rot_locs.size()); i++) {
        {   // check for collisions at 1rh
            int xr = loc.x() + rot_bins_1rh[i].second.x();
            int yr = loc.y() + rot_bins_1rh[i].second.y();
            int zr = loc.z() + rot_bins_1rh[i].second.z();

            xr = std::clamp(xr, 0, bins.x()-1);
            yr = std::clamp(yr, 0, bins.y()-1);
            zr = std::clamp(zr, 0, bins.z()-1);

            if (!gref.is_only_empty_or_volume(xr, yr, zr)) {
                if (rot_bins_1rh[i].first && 2 < ++inside_1rh) {
                    return false;
                }
                continue;
            }
        }
        {   // check for collisions at 3rh
            int xr = loc.x() + rot_bins_3rh[i].x();
            int yr = loc.y() + rot_bins_3rh[i].y();
            int zr = loc.z() + rot_bins_3rh[i].z();
            if (is_out_of_bounds({xr, yr, zr})) {
                score += 3; // the 5rh bin lies further out along the same line, so it is out-of-bounds as well
                continue;
            }

            if (!gref.is_only_empty_or_volume(xr, yr, zr)) {
                score -= 2;
                continue;
            }
            score += 2;
        }
        {   // check for collisions at 5rh
            int xr = loc.x() + rot_bins_5rh[i].x();
            int yr = loc.y() + rot_bins_5rh[i].y();
            int zr = loc.z() + rot_bins_5rh[i].z();
            if (is_out_of_bounds({xr, yr, zr})) {
                score += 1;
                continue;
            }

            if (!gref.is_only_empty_or_volume(xr, yr, zr)) {
                score -= 1;
                continue;
            }
            score += 1;
        }
    }

    auto max_points = static_cast<double>(3*rot_bins_1rh.size());
    return settings::grid::detail::min_score*max_points < score;
}