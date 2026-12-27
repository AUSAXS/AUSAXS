// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#include <solvent/SolventScattering.h>

#include <form_factor/lookup/FormFactorManager.h>
#include <hist/detail/LatticeFFT.h>
#include <solvent/BulkWater.h>
#include <solvent/SolventTables.h>
#include <utility/Exceptions.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numbers>
#include <numeric>

using namespace ausaxs;
using namespace ausaxs::solvent;

namespace {
    constexpr double distance_step = 0.05; // of the pair distributions, in Å

    double sinc(double x) {
        return std::abs(x) < 1e-4 ? 1 - x*x/6 : std::sin(x)/x;
    }

    /**
     * @brief Distribute the correlations of a lattice, given by the squared distance in units of its spacing, over distances with equal steps.
     */
    std::vector<double> distribute(const std::vector<double>& correlation, double spacing) {
        std::vector<double> pairs(static_cast<int>(std::sqrt(correlation.size())*spacing/distance_step) + 4);
        for (int i = 0; i < static_cast<int>(correlation.size()); ++i) {
            // the weights of a cubic interpolation, so that a sum over the four distances around the actual one is exact to third order
            double x = std::sqrt(i)*spacing/distance_step;
            int j = std::max(static_cast<int>(x), 1);
            double t = x - j;
            pairs[j-1] -= correlation[i]*t*(t-1)*(t-2)/6;
            pairs[j]   += correlation[i]*(t+1)*(t-1)*(t-2)/2;
            pairs[j+1] -= correlation[i]*(t+1)*t*(t-2)/2;
            pairs[j+2] += correlation[i]*(t+1)*t*(t-1)/6;
        }
        return pairs;
    }

    double debye_sum(const std::vector<double>& pairs, double q) {
        double sum = 0;
        for (int i = 0; i < static_cast<int>(pairs.size()); ++i) {sum += pairs[i]*sinc(q*i*distance_step);}
        return sum;
    }

    // the standard deviation of the Gaussian the atoms are smoothed with, in units of the lattice spacing. the lattice confuses the wave number q 
    // with 2pi/spacing - q, which this suppresses by a factor of 1000 at q = 2.5/spacing, and by far more below that
    constexpr double smoothing_width = 1.2;

    /**
     * @brief The density an atom is spread over the lattice with.
     */
    class SpreadAtom {
        public:
            SpreadAtom(form_factor::form_factor_t type, double spacing) {
                // K(r) = 1/(2pi^2) int f(q) exp(-q^2 sigma^2/2) sinc(qr) q^2 dq. a step dq repeats K with a period of 2pi/dq, which must exceed 2r
                double sigma = smoothing_width*spacing, r_max = reach(spacing), dq = 0.9*std::numbers::pi/r_max;
                std::vector<double> integrand;
                for (double q = dq; q*sigma < 6; q += dq) {
                    integrand.emplace_back(form_factor::manager::evaluate(type, q)*std::exp(-std::pow(q*sigma, 2)/2)*q*q*dq/(2*std::pow(std::numbers::pi, 2)));
                }
                step = r_max*r_max/(static_cast<int>(values.size()) - 2);
                for (int i = 0; i < static_cast<int>(values.size()); ++i) {
                    double r = std::sqrt(i*step);
                    for (int j = 0; j < static_cast<int>(integrand.size()); ++j) {values[i] += integrand[j]*sinc((j+1)*dq*r);}
                }
            }

            /**
             * @brief The distance from the atom where the density vanishes, for any form factor.
             */
            static double reach(double spacing) {
                constexpr double atom_width = 1.1; // standard deviation in Å of the widest atomic groups
                return 5*std::hypot(smoothing_width*spacing, atom_width);
            }

            // the density at the squared distance r2, which may be at most reach^2
            double operator()(double r2) const {
                double x = r2/step;
                int i = static_cast<int>(x);
                return values[i] + (x - i)*(values[i+1] - values[i]);
            }

        private:
            std::array<double, 4000> values = {}; // at equal steps in r^2
            double step;
    };
}

SolventScattering::SolventScattering([[maybe_unused]] const SolventDensity& density) {
    #if defined(POCKETFFT_AVAILABLE)
        spacing = density.spacing;
        excess = std::accumulate(density.excess.begin(), density.excess.end(), 0.);
        double diagonal = std::hypot(density.extent[0], density.extent[1], density.extent[2])*density.spacing;
        pairs = distribute(hist::detail::lattice::self_correlation(density.excess, density.extent), spacing);

        // h varies too fast to be sampled at the distances between the sites. the lattice does however resolve the scattering s(k) of the average
        // density up to about k = pi/spacing, and beyond that it falls off as k^-4, as for any object with a surface. the number of water pairs 
        // at any distance r then follows from the inverse transform, 4 pi r^2 dr/(2 pi^2) int s(k) sinc(kr) k^2 dk
        double cutoff = 0.8*std::numbers::pi/spacing;
        int resolved = static_cast<int>(std::ceil(cutoff*(diagonal + tables::pair_bins*tables::pair_bin_width)/std::numbers::pi));
        double dk = cutoff/resolved;
        std::vector<double> spectrum(4*resolved); // s(k)k^2 at k = (i+1)*dk
        double tail = 0;
        for (int i = 0; i < resolved; ++i) {
            double k = (i+1)*dk;
            spectrum[i] = average_density_scattering(k)*k*k;
            if (3*resolved <= 4*i) {tail += spectrum[i]*k*k/(resolved - (3*resolved + 3)/4);}
        }
        for (int i = resolved; i < static_cast<int>(spectrum.size()); ++i) {spectrum[i] = tail/std::pow((i+1)*dk, 2);}

        correlated_pairs.resize(tables::pair_bins);
        for (int i = 0; i < tables::pair_bins; ++i) {
            double r = (i + 0.5)*tables::pair_bin_width, sum = 0;
            for (int j = 0; j < static_cast<int>(spectrum.size()); ++j) {sum += spectrum[j]*sinc((j+1)*dk*r);}
            correlated_pairs[i] = 2*r*r*tables::pair_bin_width/std::numbers::pi*sum*dk*tables::pair_correlation[i];
        }
    #else
        throw except::invalid_argument("SolventScattering: The solvent density model requires AUSAXS to be compiled with pocketfft support.");
    #endif
}

double SolventScattering::average_density_scattering(double q) const {
    return debye_sum(pairs, q)/std::pow(SolventDensity::smoothing(q, spacing), 2);
}

double SolventScattering::intensity(double q, double f, double f_self) const {
    double sum = average_density_scattering(q);
    for (int i = 0; i < static_cast<int>(correlated_pairs.size()); ++i) {
        sum += correlated_pairs[i]*sinc(q*(i + 0.5)*tables::pair_bin_width);
    }
    return f*f*sum + excess*(f_self + 2*f*f*(bulk_water::structure_factor(q) - 1));
}

AtomSolventScattering::AtomSolventScattering(
    [[maybe_unused]] const std::vector<hist::detail::CompactCoordinates>& atoms, [[maybe_unused]] const SolventDensity& density
) {
    #if defined(POCKETFFT_AVAILABLE)
        if (density.excess.empty()) {return;}
        spacing = density.spacing;

        // all distances are in units of the lattice spacing here, and relative to the first site of the solvent density
        double reach = SpreadAtom::reach(spacing)/spacing;
        auto position = [&] (const hist::detail::CompactCoordinates& type, int i) -> std::array<double, 3> {
            const auto& o = density.origin;
            return {(type.x(i) - o.x())/spacing, (type.y(i) - o.y())/spacing, (type.z(i) - o.z())/spacing};
        };

        // the atoms have a box of their own on the same lattice, since the solvent extends further than they do
        std::array<int, 3> first, last, extent;
        first.fill(std::numeric_limits<int>::max());
        last.fill(std::numeric_limits<int>::min());
        for (const auto& type : atoms) {
            for (int i = 0; i < type.size(); ++i) {
                auto p = position(type, i);
                for (int k = 0; k < 3; ++k) {
                    first[k] = std::min(first[k], static_cast<int>(std::floor(p[k] - reach)));
                    last[k]  = std::max(last[k],  static_cast<int>(std::ceil(p[k] + reach)));
                }
            }
        }
        for (int k = 0; k < 3; ++k) {extent[k] = last[k] - first[k] + 1;}

        std::vector<double> field(static_cast<std::size_t>(extent[0])*extent[1]*extent[2]);
        const auto& types = form_factor::manager::get_active_indices();
        for (int t = 0; t < static_cast<int>(atoms.size()); ++t) {
            if (atoms[t].empty()) {continue;}
            SpreadAtom density_of(static_cast<form_factor::form_factor_t>(types[t]), spacing);
            for (int i = 0; i < atoms[t].size(); ++i) {
                auto p = position(atoms[t], i);
                for (int x = static_cast<int>(std::ceil(p[0] - reach)); x <= p[0] + reach; ++x) {
                    double x2 = (x - p[0])*(x - p[0]), y_reach = std::sqrt(std::max(reach*reach - x2, 0.));
                    for (int y = static_cast<int>(std::ceil(p[1] - y_reach)); y <= p[1] + y_reach; ++y) {
                        double xy2 = x2 + (y - p[1])*(y - p[1]), z_reach = std::sqrt(std::max(reach*reach - xy2, 0.));
                        auto* row = field.data() + (static_cast<std::size_t>(x - first[0])*extent[1] + y - first[1])*extent[2];
                        for (int z = static_cast<int>(std::ceil(p[2] - z_reach)); z <= p[2] + z_reach; ++z) {
                            row[z - first[2]] += density_of((xy2 + (z - p[2])*(z - p[2]))*spacing*spacing);
                        }
                    }
                }
            }
        }
        double cell_volume = std::pow(spacing, 3);
        for (auto& v : field) {v *= cell_volume;} // from densities to amounts

        pairs = distribute(hist::detail::lattice::cross_correlation(field, extent, first, density.excess, density.extent), spacing);
    #else
        throw except::invalid_argument("AtomSolventScattering: The solvent density model requires AUSAXS to be compiled with pocketfft support.");
    #endif
}

double AtomSolventScattering::amplitude(double q) const {
    return debye_sum(pairs, q)*std::exp(std::pow(q*smoothing_width*spacing, 2)/2)/SolventDensity::smoothing(q, spacing);
}
