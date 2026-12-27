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
#include <limits>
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
    density.origin = min - tables::reach;
    for (int k = 0; k < 3; ++k) {
        density.extent[k] = static_cast<int>(std::ceil((max[k] - min[k] + 2*tables::reach)/spacing)) + 1;
    }

    // every atom is only within reach of a few sites, so it is faster to visit these than to search for the atoms close to each site
    struct Site {
        float distance2 = std::numeric_limits<float>::max(); // to the nearest atom
        int nearest = -1;                                    // the nearest atom
        int neighbours = 0;                                  // the number of atoms within reach
    };
    auto [nx, ny, nz] = density.extent;
    std::vector<Site> sites(static_cast<std::size_t>(nx)*ny*nz);
    constexpr double reach2 = tables::reach*tables::reach;
    for (int a = 0; a < static_cast<int>(atoms.positions.size()); ++a) {
        auto p = atoms.positions[a] - density.origin;
        auto first = [&] (double x) {return std::max(0, static_cast<int>(std::ceil((x - tables::reach)/spacing)));};
        auto last  = [&] (double x, int n) {return std::min(n-1, static_cast<int>(std::floor((x + tables::reach)/spacing)));};
        for (int i = first(p.x()); i <= last(p.x(), nx); ++i) {
            double dx2 = std::pow(i*spacing - p.x(), 2);
            for (int j = first(p.y()); j <= last(p.y(), ny); ++j) {
                double dxy2 = dx2 + std::pow(j*spacing - p.y(), 2);
                if (reach2 <= dxy2) {continue;}
                auto* row = sites.data() + (static_cast<std::size_t>(i)*ny + j)*nz;
                for (int k = first(p.z()); k <= last(p.z(), nz); ++k) {
                    double dz = k*spacing - p.z();
                    auto d2 = static_cast<float>(dxy2 + dz*dz);
                    if (reach2 <= d2) {continue;}
                    ++row[k].neighbours;
                    if (d2 < row[k].distance2) {
                        row[k].distance2 = d2;
                        row[k].nearest = a;
                    }
                }
            }
        }
    }

    double bulk = bulk_water::number_density*std::pow(spacing, 3);
    density.excess.resize(sites.size());
    std::ranges::transform(sites, density.excess.begin(), [&] (const Site& site) {
        if (site.nearest == -1) {return 0.;}
        return bulk*(lookup(atoms.classes[site.nearest], site.neighbours, std::sqrt(site.distance2)) - 1);
    });
    return density;
}

Vector3<double> SolventDensity::position(int i) const {
    int k = i % extent[2], j = (i/extent[2]) % extent[1];
    return origin + Vector3<double>(i/extent[2]/extent[1], j, k)*spacing;
}

double SolventDensity::displaced_volume() const {
    return -std::accumulate(excess.begin(), excess.end(), 0.)/bulk_water::number_density;
}
