// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#include <hist/histogram_manager/HistogramManagerMTSolventDensity.h>

#include <data/Molecule.h>  // IWYU pragma: keep
#include <hist/detail/BinEstimate.h>
#include <hist/detail/CompactCoordinatesFactory.h>
#include <hist/distance_calculator/Calculator.h>
#include <hist/distance_calculator/HistogramStore.h>
#include <hist/histogram_manager/detail/ManagerResults.h>
#include <hist/scattering_model/DistanceHistogram.h>
#include <hist/scattering_model/ScatteringModelSolventDensity.h>
#include <settings/ExvSettings.h>
#include <solvent/SolventDensity.h>
#include <solvent/SolventScattering.h>
#include <utility/Logging.h>

#include <vector>

using namespace ausaxs;
using namespace ausaxs::hist;

HistogramManagerMTSolventDensity::~HistogramManagerMTSolventDensity() = default;

std::unique_ptr<DistanceHistogram> HistogramManagerMTSolventDensity::calculate() {
    return calculate_all();
}

std::unique_ptr<IScatteringModel> HistogramManagerMTSolventDensity::calculate_all() {
    logging::log("HistogramManagerMTSolventDensity::calculate: starting calculation");

    auto density = solvent::SolventDensity::create(this->protein, settings::exv::solvent_spacing);
    std::vector<int> sites; // most of the lattice is undisturbed bulk solvent, which does not scatter
    for (int i = 0; i < static_cast<int>(density.excess.size()); ++i) {
        if (density.excess[i] != 0) {sites.emplace_back(i);}
    }
    detail::CompactCoordinates data_s;
    data_s.resize(static_cast<int>(sites.size()));
    for (int i = 0; i < data_s.size(); ++i) {
        data_s.set_position(i, density.position(sites[i]));
        data_s.get_weight(i) = static_cast<float>(density.excess[sites[i]]);
    }

    // the form factors carry the scattering lengths of the atoms, so they must have unit weight
    auto data_a = detail::factory::construct_from_atoms<true>(this->protein);
    for (auto& a : data_a) {a.set_weights(1);}

    int bin_count = detail::required_bin_count(data_a, data_s), classes = static_cast<int>(data_a.size());
    distance_calculator::HistogramStore<true> store_a(bin_count, classes), store_s(bin_count, classes);
    int aa = store_a.allocate_3d(), aw = store_a.allocate_2d(), ww = store_a.allocate_1d(); // there are no waters, so aw and ww stay empty
    int as = store_s.allocate_2d();
    distance_calculator::Calculator<true, UNIT_WEIGHTS> calculator_a(store_a);
    calculator_a.enqueue_calculate_self(data_a, aa);
    distance_calculator::Calculator<true, !UNIT_WEIGHTS> calculator_s(store_s);
    calculator_s.enqueue_calculate_cross(data_a, data_s, as, 1);

    // the solvent-solvent term runs on the calling thread, overlapping with the jobs above
    solvent::SolventScattering scattering(density);
    calculator_a.run();
    calculator_s.run();

    auto atomic = detail::export_distributions<true, true>(store_a, aa, aw, ww);
    return std::make_unique<ScatteringModelSolventDensity>(
        Distribution3D<Shape::Triangular>(std::move(atomic.p_aa)),
        Distribution2D(std::move(atomic.p_aw)),
        Distribution1D(std::move(atomic.p_ww)),
        std::move(atomic.self_aa),
        atomic.self_ww,
        std::move(atomic.p_tot),
        store_s.export_2d(as),
        density.spacing,
        std::move(scattering)
    );
}
