// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#include <solvent/BulkWater.h>

#include <form_factor/FormFactorType.h>
#include <form_factor/GroupGeometry.h>
#include <form_factor/lookup/FormFactorManager.h>
#include <math/ConstexprMath.h>
#include <settings/ScatteringSettings.h>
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

bulk_water::FormFactor bulk_water::form_factor(double q) {
    using form_factor::form_factor_t;
    namespace manager = form_factor::manager;
    if (settings::scattering::radiation != settings::scattering::Radiation::XRay) {
        return {.amplitude = manager::evaluate(form_factor_t::WATER, q), .self = manager::evaluate_self(form_factor_t::WATER, q)};
    }
    const auto& geometry = form_factor::group::H2O;
    double decay = std::exp(-q*q/(2*2.2*2.2));
    double hydrogen = manager::evaluate(form_factor_t::H, q);
    double oxygen = manager::evaluate(form_factor_t::WATER, q) - geometry.hydrogens*hydrogen*math::sinc(q*geometry.d_xh); // the plain atoms
    oxygen *= 1 + 0.12*decay;
    hydrogen *= 1 - 0.48*decay;
    return {
        .amplitude = oxygen + 2*hydrogen*math::sinc(q*geometry.d_xh),
        .self = oxygen*oxygen + 2*hydrogen*hydrogen*(1 + math::sinc(q*geometry.d_hh)) + 4*oxygen*hydrogen*math::sinc(q*geometry.d_xh)
    };
}
