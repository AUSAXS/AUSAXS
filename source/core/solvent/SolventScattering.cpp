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
#include <numbers>
#include <numeric>

using namespace ausaxs;
using namespace ausaxs::solvent;

namespace {
    double sinc(double x) {
        return std::abs(x) < 1e-4 ? 1 - x*x/6 : std::sin(x)/x;
    }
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
        spacing = density.spacing;
        excess = std::accumulate(density.excess.begin(), density.excess.end(), 0.);
        double diagonal = std::hypot(density.extent[0], density.extent[1], density.extent[2])*density.spacing;
        pairs.resize(static_cast<int>(std::ceil(diagonal/bin_width)) + 1);
        hist::detail::lattice::self_correlation(density.excess, density.extent, [&] (const std::array<int, 3>& d, double count) {
            double distance = std::sqrt(static_cast<double>(d[0])*d[0] + static_cast<double>(d[1])*d[1] + static_cast<double>(d[2])*d[2])*density.spacing;
            pairs[static_cast<int>(std::round(distance/bin_width))] += {count, count*distance};
        });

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
    return debye_sum(pairs, bin_width, q)/std::pow(SolventDensity::smoothing(q, spacing), 2);
}

double SolventScattering::intensity(double q, double f, double f_self) const {
    double sum = average_density_scattering(q);
    for (int i = 0; i < static_cast<int>(correlated_pairs.size()); ++i) {
        sum += correlated_pairs[i]*sinc(q*(i + 0.5)*tables::pair_bin_width);
    }
    return f*f*sum + excess*(f_self + 2*f*f*(bulk_water::structure_factor(q) - 1));
}
