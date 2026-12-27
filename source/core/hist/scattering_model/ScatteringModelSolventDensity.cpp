// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#include <hist/scattering_model/ScatteringModelSolventDensity.h>

#include <constants/ConstantsAxes.h>
#include <form_factor/FormFactorType.h>
#include <form_factor/lookup/FormFactorManager.h>
#include <settings/HistogramSettings.h>
#include <utility/MultiThreading.h>

#include <utility>

using namespace ausaxs;
using namespace ausaxs::hist;

ScatteringModelSolventDensity::ScatteringModelSolventDensity(
    hist::Distribution3D<hist::Shape::Triangular>&& p_aa, 
    hist::Distribution2D&& p_aw, 
    hist::Distribution1D&& p_ww,
    std::vector<double>&& self_aa,
    double self_ww,
    hist::WeightedDistribution1D&& p_tot,
    hist::WeightedDistribution2D&& p_as,
    double spacing,
    solvent::SolventScattering&& solvent
) : ScatteringModelNoExv(std::move(p_aa), std::move(p_aw), std::move(p_ww), std::move(self_aa), self_ww, std::move(p_tot)), 
    p_as(std::move(p_as)), spacing(spacing), solvent(std::move(solvent)) 
{}

ScatteringModelSolventDensity::SolventTerms ScatteringModelSolventDensity::evaluate_solvent(double q) const {
    using form_factor::form_factor_t;
    const auto& types = form_factor::manager::get_active_indices();
    double f_water = form_factor::manager::evaluate(form_factor_t::WATER, q);

    double atoms = 0;
    for (int ff = form_factor::start_index_for_explicit_exv(); ff < form_factor::get_active_count(); ++ff) {
        if (ff == form_factor::water_bin) {continue;}
        atoms += form_factor::manager::evaluate(static_cast<form_factor_t>(types[ff]), q)*solvent::debye_sum(p_as.row(ff), settings::axes::bin_width, q);
    }
    return {
        .atom_solvent = 2*f_water*atoms/solvent::SolventDensity::smoothing(q, spacing), 
        .solvent_solvent = solvent.intensity(q, f_water, form_factor::manager::evaluate_self(form_factor_t::WATER, q))
    };
}

void ScatteringModelSolventDensity::cache_refresh_intensity_exv(const std::vector<double>& /*cx*/, bool /*cw_changed*/, bool cx_changed) const {
    if (!cx_changed) {return;}
    int bins = constants::axes::q_axis.sub_axis_covering(settings::axes::qmin, settings::axes::qmax).bins;
    int q0 = constants::axes::q_axis.get_bin(settings::axes::qmin);
    utility::multi_threading::get_global_pool()->detach_blocks(0, bins, [this, q0] (int start, int end) {
        for (int i = start; i < end; ++i) {
            auto [as, ss] = evaluate_solvent(constants::axes::q_vals[q0+i]);
            cache.intensity_profiles.ax[i] = -as; // the base class subtracts this term, since an excluded volume is a lack of solvent
            cache.intensity_profiles.xx[i] = ss;
        }
    });
}

std::vector<double> ScatteringModelSolventDensity::debye_transform_direct(const std::vector<double>& q) const {
    auto I = ScatteringModelNoExv::debye_transform_direct(q);
    auto* pool = utility::multi_threading::get_global_pool();
    pool->detach_blocks(0, static_cast<int>(q.size()), [&] (int start, int end) {
        for (int i = start; i < end; ++i) {
            auto [as, ss] = evaluate_solvent(q[i]);
            I[i] += as*get_atomic_debye_waller_factor(q[i], free_params.DW_sigma_atomic) + ss;
        }
    });
    pool->wait();
    return I;
}
