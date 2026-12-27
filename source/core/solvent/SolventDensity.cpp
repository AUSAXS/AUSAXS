// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#include <solvent/SolventDensity.h>

#include <data/Body.h>  // IWYU pragma: keep
#include <data/Molecule.h>
#include <form_factor/FormFactorType.h>
#include <solvent/BulkWater.h>
#include <solvent/SolventTables.h>
#include <utility/MultiThreading.h>

#include <algorithm>
#include <cassert>
#include <cmath>
#include <numeric>
#include <span>
#include <vector>

using namespace ausaxs;
using namespace ausaxs::solvent;

namespace {
    /**
     * @brief A heavy atom and what it is bound to, which decides where water binds to it.
     */
    struct SolvatedAtom {
        Vector3<double> position;
        int atom_class = 0;     // first index of tables::atom_features
        Vector3<double> axis;   // points away from the atoms it is bound to; zero if they surround it
        Vector3<double> normal; // of the plane of its bonds, or of those of its neighbour for an end atom; zero if there is no such plane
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
     * @brief Give the plain atoms of a structure with explicit hydrogens the classes of the groups they form with them.
     * @param atoms The atoms, sorted along x.
     */
    void bind_hydrogens(std::vector<SolvatedAtom>& atoms, const std::vector<Vector3<double>>& hydrogens) {
        constexpr int carbon = 0, nitrogen = 4, oxygen = 8, hydroxyl = 10;
        constexpr double limit = 1.45; // the longest bond is that of S-H, 1.34 Å
        std::vector<int> bound(atoms.size());
        for (const auto& h : hydrogens) {
            int nearest = -1;
            double distance2 = limit*limit;
            auto first = std::ranges::lower_bound(atoms, h.x() - limit, {}, [] (const auto& a) {return a.position.x();});
            for (auto atom = first; atom != atoms.end() && atom->position.x() < h.x() + limit; ++atom) {
                if (double d2 = h.distance2(atom->position); d2 < distance2) {
                    distance2 = d2;
                    nearest = static_cast<int>(atom - atoms.begin());
                }
            }
            if (nearest != -1) {++bound[nearest];}
        }
        for (int i = 0; i < static_cast<int>(atoms.size()); ++i) {
            auto& c = atoms[i].atom_class;
            if (c == carbon || c == nitrogen) {c += std::min(bound[i], 3);}
            else if (c == oxygen && 0 < bound[i]) {c = hydroxyl;}
        }
    }

    /**
     * @brief The heavy atoms of the molecule with their classes, sorted along x.
     */
    std::vector<SolvatedAtom> classify_atoms(observer_ptr<const data::Molecule> molecule) {
        constexpr int oxygen = 8, carboxylate = 9, hydroxyl = 10;
        std::vector<SolvatedAtom> atoms;
        std::vector<Vector3<double>> hydrogens;
        std::vector<int> oxygens;
        for (const auto& atom : molecule->iterate_atoms()) {
            auto type = atom.form_factor_type();
            if (type == form_factor::form_factor_t::H || type == form_factor::form_factor_t::D) {
                hydrogens.emplace_back(atom.coordinates());
                continue;
            }
            int c = classify(type);
            if (c == oxygen || c == hydroxyl) {oxygens.emplace_back(static_cast<int>(atoms.size()));}
            atoms.push_back({.position = atom.coordinates(), .atom_class = c, .axis = {}, .normal = {}});
        }

        // carboxylates bind far more water than other oxygens, but share their form factor type, so they are recognized by their geometry.
        // sorting along x limits the search to a thin slab
        std::ranges::sort(oxygens, {}, [&] (int i) {return atoms[i].position.x();});
        constexpr double limit = tables::carboxylate_distance;
        for (int i = 0; i < static_cast<int>(oxygens.size()); ++i) {
            const auto& p = atoms[oxygens[i]].position;
            for (int j = i+1; j < static_cast<int>(oxygens.size()) && atoms[oxygens[j]].position.x() - p.x() < limit; ++j) {
                if (p.distance2(atoms[oxygens[j]].position) < limit*limit) {
                    atoms[oxygens[i]].atom_class = carboxylate;
                    atoms[oxygens[j]].atom_class = carboxylate;
                }
            }
        }
        std::ranges::sort(atoms, {}, [] (const auto& a) {return a.position.x();});
        bind_hydrogens(atoms, hydrogens);
        return atoms;
    }

    /**
     * @brief Find the axis and the normal of each atom from the positions of the atoms alone.
     * @param atoms The atoms, sorted along x.
     */
    void find_orientations(std::vector<SolvatedAtom>& atoms) {
        std::vector<std::vector<int>> bonds(atoms.size());
        for (int i = 0; i < static_cast<int>(atoms.size()); ++i) {
            const auto& p = atoms[i].position;
            for (int j = i+1; j < static_cast<int>(atoms.size()) && atoms[j].position.x() - p.x() < tables::bond_length; ++j) {
                if (p.distance2(atoms[j].position) < tables::bond_length*tables::bond_length) {
                    bonds[i].emplace_back(j);
                    bonds[j].emplace_back(i);
                }
            }
        }

        auto unit = [] (const Vector3<double>& v) {
            constexpr double degenerate = 0.15; // shorter vectors have no well-defined direction
            double length = v.norm();
            return degenerate < length ? v/length : Vector3<double>{0, 0, 0};
        };
        std::vector<Vector3<double>> plane;
        for (int i = 0; i < static_cast<int>(atoms.size()); ++i) {
            if (bonds[i].empty()) {continue;}
            const auto& p = atoms[i].position;
            plane.clear();
            Vector3<double> centre{0, 0, 0};
            for (int j : bonds[i]) {
                centre += atoms[j].position;
                plane.emplace_back(atoms[j].position - p);
            }
            atoms[i].axis = unit(p - centre/static_cast<double>(bonds[i].size()));

            if (bonds[i].size() == 1) { // use the bonds of the neighbour instead
                int neighbour = bonds[i].front();
                plane = {p - atoms[neighbour].position};
                for (int j : bonds[neighbour]) {
                    if (j != i) {plane.emplace_back(atoms[j].position - atoms[neighbour].position);}
                }
            }
            if (plane.size() < 2) {continue;}
            auto normal = unit(plane[0].cross(plane[1]));
            bool planar = std::all_of(plane.begin()+2, plane.end(), [&] (const auto& bond) {return std::abs(normal.dot(bond)) <= 0.3*bond.norm();});
            if (planar) {atoms[i].normal = normal;}
        }
    }

    using features_t = std::array<float, tables::features>;

    /**
     * @brief The logarithm of the density at a point with the features @a z, up to a constant.
     */
    float evaluate_network(const features_t& z) {
        const auto& net = tables::network;
        std::array<float, tables::hidden> first, second;
        for (int i = 0; i < tables::hidden; ++i) {
            first[i] = std::tanh(std::inner_product(z.begin(), z.end(), net.input_weights[i].begin(), net.input_bias[i]));
        }
        for (int i = 0; i < tables::hidden; ++i) {
            second[i] = std::tanh(std::inner_product(first.begin(), first.end(), net.hidden_weights[i].begin(), net.hidden_bias[i]));
        }
        return std::inner_product(second.begin(), second.end(), net.output.begin(), std::inner_product(z.begin(), z.end(), net.direct.begin(), 0.f));
    }

    struct Samples {
        std::vector<float> density;   // relative to bulk
        std::size_t surface = 0;      // the number of points in the layer that measures the surface area, see SolventDensity::surface
    };

    /**
     * @brief The density relative to bulk at each point of a lattice.
     * @param atoms The atoms, sorted along x.
     */
    Samples sample(const std::vector<SolvatedAtom>& atoms, const Vector3<double>& origin, const std::array<int, 3>& extent, double spacing) {
        auto [nx, ny, nz] = extent;
        Samples samples;
        samples.density.resize(static_cast<std::size_t>(nx)*ny*nz);
        std::vector<std::size_t> surface(nx);
        const float undisturbed = evaluate_network({});

        // visit the points in the plane x = i*spacing which are within reach of any of the atoms
        auto visit = [&] (int i, auto&& f) {
            double x = origin.x() + i*spacing;
            auto first = std::ranges::lower_bound(atoms, x - tables::reach, {}, [] (const auto& a) {return a.position.x();});
            for (auto atom = first; atom != atoms.end() && atom->position.x() < x + tables::reach; ++atom) {
                double dx = x - atom->position.x(), py = atom->position.y() - origin.y(), pz = atom->position.z() - origin.z();
                double y_reach = std::sqrt(std::max(tables::reach*tables::reach - dx*dx, 0.));
                for (int j = static_cast<int>(std::ceil((py - y_reach)/spacing)); j <= (py + y_reach)/spacing; ++j) {
                    double dy = j*spacing - py;
                    double z_reach = std::sqrt(std::max(tables::reach*tables::reach - dx*dx - dy*dy, 0.));
                    int begin = static_cast<int>(std::ceil((pz - z_reach)/spacing)), end = static_cast<int>(std::floor((pz + z_reach)/spacing));
                    f(*atom, static_cast<std::size_t>(j)*nz, begin, end, dx, dy, pz);
                }
            }
        };

        auto plane = [&] (int i) {
            constexpr auto reach2 = static_cast<float>(tables::reach*tables::reach), contact2 = static_cast<float>(tables::contact*tables::contact);
            std::vector<float> distance2(static_cast<std::size_t>(ny)*nz, reach2); // to the nearest atom
            visit(i, [&] (const SolvatedAtom&, std::size_t row, int begin, int end, double dx, double dy, double pz) {
                auto dxy2 = static_cast<float>(dx*dx + dy*dy);
                for (int k = begin; k <= end; ++k) {
                    auto dz = static_cast<float>(k*spacing - pz);
                    distance2[row + k] = std::min(distance2[row + k], dxy2 + dz*dz);
                }
            });

            std::vector<features_t> features(distance2.size());
            visit(i, [&] (const SolvatedAtom& atom, std::size_t row, int begin, int end, double dx, double dy, double pz) {
                const auto& table = tables::atom_features[atom.atom_class];
                for (int k = begin; k <= end; ++k) {
                    if (distance2[row + k] <= contact2) {continue;} // inside the molecule
                    double dz = k*spacing - pz;
                    auto distance = static_cast<float>(std::sqrt(dx*dx + dy*dy + dz*dz));
                    float x = tables::knot(distance);
                    int knot = std::min(static_cast<int>(x), tables::knots - 2);
                    float t = x - static_cast<float>(knot);

                    // the angles to the axis and the normal determine where a hydrogen bond may form
                    Vector3<double> d(dx, dy, dz);
                    auto a = static_cast<float>(d.dot(atom.axis))/distance, n = static_cast<float>(d.dot(atom.normal))/distance;
                    const std::array<float, tables::channels> direction = {1, a, a*a, a*a*a, n*n, n*n*a, a*a*a*a};
                    auto& z = features[row + k];
                    for (int c = 0; c < tables::channels; ++c) {
                        for (int m = 0; m < tables::features; ++m) {
                            z[m] += direction[c]*((1 - t)*table[knot][c][m] + t*table[knot+1][c][m]);
                        }
                    }
                }
            });

            auto* density = samples.density.data() + static_cast<std::size_t>(i)*ny*nz;
            for (std::size_t p = 0; p < distance2.size(); ++p) {
                if (reach2 <= distance2[p]) {continue;}
                constexpr float highest = 3.5; // no site is occupied more often than this in the simulations
                density[p] = distance2[p] <= contact2 ? -1 : std::expm1(std::min(evaluate_network(features[p]) - undisturbed, highest));
                if (9 < distance2[p] && distance2[p] < 16) {++surface[i];}
            }
        };

        auto* pool = utility::multi_threading::get_global_pool();
        pool->detach_loop(0, nx, plane);
        pool->wait();
        samples.surface = std::accumulate(surface.begin(), surface.end(), std::size_t(0));
        return samples;
    }
}

SolventDensity SolventDensity::create(observer_ptr<const data::Molecule> molecule, double spacing) {
    assert(molecule != nullptr && "SolventDensity::create: molecule is nullptr.");
    assert(0 < spacing && "SolventDensity::create: the lattice spacing must be positive.");
    SolventDensity density;
    density.spacing = spacing;
    auto atoms = classify_atoms(molecule);
    if (atoms.empty()) {return density;}
    find_orientations(atoms);

    Vector3<double> min = atoms.front().position, max = min;
    for (const auto& atom : atoms) {
        for (int k = 0; k < 3; ++k) {
            min[k] = std::min(min[k], atom.position[k]);
            max[k] = std::max(max[k], atom.position[k]);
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
    auto [fine, surface] = sample(atoms, density.origin, fine_extent, spacing/2);
    auto [nx, ny, nz] = density.extent;
    density.excess.resize(static_cast<std::size_t>(nx)*ny*nz);
    double water_per_point = bulk_water::number_density*std::pow(spacing/2, 3);
    density.surface = static_cast<double>(surface)*water_per_point;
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
