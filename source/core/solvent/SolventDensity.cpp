// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#include <solvent/SolventDensity.h>

#include <data/Body.h>  // IWYU pragma: keep
#include <data/Molecule.h>
#include <form_factor/FormFactorType.h>
#include <solvent/BulkWater.h>
#include <solvent/SolventTables.h>

#include <algorithm>
#include <cassert>
#include <cmath>
#include <numeric>

using namespace ausaxs;
using namespace ausaxs::solvent;

namespace {
    struct ClassifiedAtoms {
        std::vector<Vector3<double>> positions;
        std::vector<int> classes; // first index of tables::density
    };

    int classify(form_factor::form_factor_t type) {
        using form_factor::form_factor_t;
        switch (type) {
            case form_factor_t::C:   return 0;
            case form_factor_t::CH:  return 1;
            case form_factor_t::CH2: return 2;
            case form_factor_t::CH3: return 3;
            case form_factor_t::N:   return 4;
            case form_factor_t::NH:  return 5;
            case form_factor_t::NH2: return 6;
            case form_factor_t::NH3: return 7;
            case form_factor_t::O:   return 8;
            case form_factor_t::OH:  return 10;
            case form_factor_t::S:
            case form_factor_t::SH:  return 11;
            default:                 return 12;
        }
    }

    /**
     * @brief The heavy atoms of the molecule with their classes. The tables only know the hydrogens through the type of the atom they are bound to.
     */
    ClassifiedAtoms classify_atoms(observer_ptr<const data::Molecule> molecule) {
        constexpr int oxygen = 8, carboxylate = 9, hydroxyl = 10;
        ClassifiedAtoms atoms;
        std::vector<int> oxygens;
        for (const auto& atom : molecule->iterate_atoms()) {
            auto type = atom.form_factor_type();
            if (type == form_factor::form_factor_t::H || type == form_factor::form_factor_t::D) {continue;}
            int c = classify(type);
            if (c == oxygen || c == hydroxyl) {oxygens.emplace_back(static_cast<int>(atoms.positions.size()));}
            atoms.positions.emplace_back(atom.coordinates());
            atoms.classes.emplace_back(c);
        }

        // carboxylates bind far more water than other oxygens, but share their form factor type, so they are recognized by their geometry.
        // sorting along x limits the search to a thin slab
        std::ranges::sort(oxygens, {}, [&] (int i) {return atoms.positions[i].x();});
        constexpr double limit = tables::carboxylate_distance;
        for (int i = 0; i < static_cast<int>(oxygens.size()); ++i) {
            const auto& p = atoms.positions[oxygens[i]];
            for (int j = i+1; j < static_cast<int>(oxygens.size()) && atoms.positions[oxygens[j]].x() - p.x() < limit; ++j) {
                if (p.distance2(atoms.positions[oxygens[j]]) < limit*limit) {
                    atoms.classes[oxygens[i]] = carboxylate;
                    atoms.classes[oxygens[j]] = carboxylate;
                }
            }
        }
        return atoms;
    }

    /**
     * @brief Interpolate the tabulated density in the distance to the nearest atom.
     */
    double lookup(int atom_class, int neighbours, double distance) {
        auto burial = std::ranges::upper_bound(tables::burial_edges, neighbours) - tables::burial_edges.begin();
        const auto& row = tables::density[atom_class][burial];
        double x = std::clamp(distance/tables::bin_width - 0.5, 0., tables::bins - 1.001);
        int i = static_cast<int>(x);
        return std::lerp(static_cast<double>(row[i]), static_cast<double>(row[i+1]), x - i);
    }

    /**
     * @brief The density relative to bulk at each point of a lattice.
     */
    std::vector<double> sample(const ClassifiedAtoms& atoms, const Vector3<double>& origin, const std::array<int, 3>& extent, double spacing) {
        auto [nx, ny, nz] = extent;
        std::size_t size = static_cast<std::size_t>(nx)*ny*nz;
        constexpr auto reach2 = static_cast<float>(tables::reach*tables::reach);
        std::vector<float> distance2(size, reach2); // to the nearest atom
        std::vector<int> nearest(size, -1);         // the nearest atom within reach
        std::vector<int> neighbours(size, 0);       // the number of atoms within reach

        // every atom is only within reach of a few points, so it is faster to visit these than to search for the atoms close to each point
        for (int a = 0; a < static_cast<int>(atoms.positions.size()); ++a) {
            auto p = atoms.positions[a] - origin;
            auto first = [&] (double x) {return std::max(0, static_cast<int>(std::ceil((x - tables::reach)/spacing)));};
            auto last  = [&] (double x, int n) {return std::min(n-1, static_cast<int>(std::floor((x + tables::reach)/spacing)));};
            int k0 = first(p.z()), k1 = last(p.z(), nz);
            for (int i = first(p.x()); i <= last(p.x(), nx); ++i) {
                double dx2 = std::pow(i*spacing - p.x(), 2);
                for (int j = first(p.y()); j <= last(p.y(), ny); ++j) {
                    auto dxy2 = static_cast<float>(dx2 + std::pow(j*spacing - p.y(), 2));
                    if (reach2 <= dxy2) {continue;}
                    std::size_t row = (static_cast<std::size_t>(i)*ny + j)*nz;
                    auto* row_distance2 = distance2.data() + row;
                    auto* row_nearest = nearest.data() + row;
                    auto* row_neighbours = neighbours.data() + row;
                    for (int k = k0; k <= k1; ++k) { // free of branches so it can be vectorized
                        float dz = static_cast<float>(k)*static_cast<float>(spacing) - static_cast<float>(p.z());
                        float d2 = dxy2 + dz*dz;
                        bool closer = d2 < row_distance2[k];
                        row_neighbours[k] += d2 < reach2;
                        row_nearest[k] = closer ? a : row_nearest[k];
                        row_distance2[k] = closer ? d2 : row_distance2[k];
                    }
                }
            }
        }

        std::vector<double> density(size);
        for (std::size_t i = 0; i < size; ++i) {
            if (nearest[i] == -1) {continue;}
            density[i] = lookup(atoms.classes[nearest[i]], neighbours[i], std::sqrt(distance2[i])) - 1;
        }
        return density;
    }
}

SolventDensity SolventDensity::create(observer_ptr<const data::Molecule> molecule, double spacing) {
    assert(molecule != nullptr && "SolventDensity::create: molecule is nullptr.");
    assert(0 < spacing && "SolventDensity::create: the lattice spacing must be positive.");
    SolventDensity density;
    density.spacing = spacing;
    auto atoms = classify_atoms(molecule);
    if (atoms.positions.empty()) {return density;}

    Vector3<double> min = atoms.positions.front(), max = min;
    for (const auto& p : atoms.positions) {
        for (int k = 0; k < 3; ++k) {
            min[k] = std::min(min[k], p[k]);
            max[k] = std::max(max[k], p[k]);
        }
    }
    double margin = tables::reach + spacing; // the averages extend one site further than the density itself
    density.origin = min - margin;
    std::array<int, 3> fine_extent;
    for (int k = 0; k < 3; ++k) {
        density.extent[k] = static_cast<int>(std::ceil((max[k] - min[k] + 2*margin)/spacing)) + 1;
        fine_extent[k] = 2*density.extent[k] - 1;
    }

    // sample the density at half the spacing, and give every point to the sites around it in proportion to their proximity
    auto fine = sample(atoms, density.origin, fine_extent, spacing/2);
    auto [nx, ny, nz] = density.extent;
    density.excess.resize(static_cast<std::size_t>(nx)*ny*nz);
    double water_per_point = bulk_water::number_density*std::pow(spacing/2, 3);
    std::size_t point = 0;
    for (int i = 0; i < fine_extent[0]; ++i) {
        for (int j = 0; j < fine_extent[1]; ++j) {
            for (int k = 0; k < fine_extent[2]; ++k, ++point) {
                if (fine[point] == 0) {continue;}
                // a point halfway between two sites along an axis is shared equally by them
                int shares = (1 + i%2)*(1 + j%2)*(1 + k%2);
                for (int x = i/2; x <= (i+1)/2; ++x) {
                    for (int y = j/2; y <= (j+1)/2; ++y) {
                        for (int z = k/2; z <= (k+1)/2; ++z) {
                            density.excess[(static_cast<std::size_t>(x)*ny + y)*nz + z] += water_per_point*fine[point]/shares;
                        }
                    }
                }
            }
        }
    }
    return density;
}

double SolventDensity::smoothing(double q, double spacing) {
    // the average along one axis has the transform cos^2(q_x*spacing/4). this is its orientational average to fourth order in the exponent
    double x2 = std::pow(q*spacing/4, 2);
    return std::exp(-x2 - x2*x2/10);
}

Vector3<double> SolventDensity::position(int i) const {
    int k = i % extent[2], j = (i/extent[2]) % extent[1];
    return origin + Vector3<double>(i/extent[2]/extent[1], j, k)*spacing;
}

double SolventDensity::displaced_volume() const {
    return -std::accumulate(excess.begin(), excess.end(), 0.)/bulk_water::number_density;
}
