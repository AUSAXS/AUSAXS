// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#include <solvent/BulkWater.h>

#include <solvent/SolventTables.h>

#include <cmath>
#include <numbers>

using namespace ausaxs;
using namespace ausaxs::solvent;

double bulk_water::structure_factor(double q) {
    double sum = 0;
    for (int i = 0; i < tables::pair_bins; ++i) {
        double r = (i + 0.5)*tables::pair_bin_width;
        double qr = q*r;
        sum += tables::pair_correlation[i]*r*r*(qr < 1e-6 ? 1 : std::sin(qr)/qr);
    }
    return 1 + 4*std::numbers::pi*number_density*tables::pair_bin_width*sum;
}
