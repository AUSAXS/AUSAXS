// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#include <solvent/SolventScattering.h>

#include <hist/detail/LatticeFFT.h>
#include <solvent/BulkWater.h>
#include <solvent/SolventTables.h>
#include <utility/Exceptions.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <numeric>

using namespace ausaxs;
using namespace ausaxs::solvent;

namespace {
    double sinc(double x) {
        return std::abs(x) < 1e-4 ? 1 - x*x/6 : std::sin(x)/x;
    }

    /**
     * @brief How the pairs of two cells are distributed over the bins of h, for each displacement of the cells within its reach.
     *
     * h varies on a much finer scale than the lattice, so sampling it at the distance between the cell centres would be far too coarse.
     */
    class CellPairDistances {
        public:
            explicit CellPairDistances(double spacing) : spacing(spacing), cells(static_cast<int>(std::ceil(reach/spacing)) + 1) {
                // the displacement between two uniformly distributed points in different cells has a triangular distribution along each axis
                for (int i = -samples+1; i < samples; ++i) {
                    offsets[i+samples-1] = static_cast<double>(i)/samples;
                    weights[i+samples-1] = (1 - std::abs(offsets[i+samples-1]))/samples;
                }
            }

            bool in_range(const std::array<int, 3>& d) const {
                return std::ranges::all_of(d, [this] (int x) {return std::abs(x) <= cells;});
            }

            void add(const std::array<int, 3>& d, double count, std::vector<double>& bins) const {
                for (std::size_t i = 0; i < offsets.size(); ++i) {
                    double dx = (d[0] + offsets[i])*spacing;
                    for (std::size_t j = 0; j < offsets.size(); ++j) {
                        double dy = (d[1] + offsets[j])*spacing;
                        for (std::size_t k = 0; k < offsets.size(); ++k) {
                            double dz = (d[2] + offsets[k])*spacing;
                            auto bin = static_cast<int>(std::sqrt(dx*dx + dy*dy + dz*dz)/tables::pair_bin_width);
                            if (bin < tables::pair_bins) {bins[bin] += count*weights[i]*weights[j]*weights[k];}
                        }
                    }
                }
            }

        private:
            static constexpr int samples = 4;
            static constexpr double reach = tables::pair_bins*tables::pair_bin_width;
            double spacing;
            int cells;
            std::array<double, 2*samples-1> offsets{}, weights{};
    };
}

double solvent::sinc_derivative(double q, double d) {
    double x = q*d;
    return std::abs(x) < 1e-4 ? -q*x/3 : (std::cos(x) - std::sin(x)/x)/d;
}

double solvent::debye_sum(std::span<const hist::detail::WeightedEntry> pairs, double bin_width, double q) {
    double sum = 0;
    for (std::size_t i = 0; i < pairs.size(); ++i) {
        if (pairs[i].value == 0 && pairs[i].bin_center == 0) {continue;}
        double d = static_cast<double>(i)*bin_width;
        sum += pairs[i].value*sinc(q*d) + (pairs[i].bin_center - pairs[i].value*d)*sinc_derivative(q, d);
    }
    return sum;
}

SolventScattering::SolventScattering([[maybe_unused]] const SolventDensity& density) {
    #if defined(POCKETFFT_AVAILABLE)
        excess = std::accumulate(density.excess.begin(), density.excess.end(), 0.);
        double diagonal = std::hypot(density.extent[0], density.extent[1], density.extent[2])*density.spacing;
        pairs.resize(static_cast<int>(std::ceil(diagonal/bin_width)) + 1);
        correlated_pairs.resize(tables::pair_bins);

        CellPairDistances cell_distances(density.spacing);
        hist::detail::lattice::self_correlation(density.excess, density.extent, [&] (const std::array<int, 3>& d, double count) {
            double distance = std::sqrt(static_cast<double>(d[0])*d[0] + static_cast<double>(d[1])*d[1] + static_cast<double>(d[2])*d[2])*density.spacing;
            pairs[static_cast<int>(std::round(distance/bin_width))] += {count, count*distance};
            if (cell_distances.in_range(d)) {cell_distances.add(d, count, correlated_pairs);}
        });
        std::ranges::transform(correlated_pairs, tables::pair_correlation, correlated_pairs.begin(), std::multiplies<>());
    #else
        throw except::invalid_argument("SolventScattering: The solvent density model requires AUSAXS to be compiled with pocketfft support.");
    #endif
}

double SolventScattering::intensity(double q, double f, double f_self) const {
    double sum = debye_sum(pairs, bin_width, q);
    for (int i = 0; i < static_cast<int>(correlated_pairs.size()); ++i) {
        sum += correlated_pairs[i]*sinc(q*(i + 0.5)*tables::pair_bin_width);
    }
    return f*f*sum + excess*(f_self + 2*f*f*(bulk_water::structure_factor(q) - 1));
}
