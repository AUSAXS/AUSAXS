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
#include <settings/HistogramSettings.h>
#include <solvent/SolventDensity.h>
#include <solvent/SolventScattering.h>
#include <utility/Logging.h>

#include <span>
#include <vector>

using namespace ausaxs;
using namespace ausaxs::hist;

namespace {
    /**
     * @brief Move the pairs of each bin to the distances i*bin_width, such that a Debye sum over these alone is accurate.
     *
     * The atoms and the solvent nearly cancel, so the usual sum over the mean distance of each bin is not accurate enough for the atoms. Here
     * every bin is shared with its neighbours to also match how its pairs are spread, assuming that they fill it uniformly.
     */
    void share_bins(std::span<hist::detail::WeightedEntry> pairs) {
        double width = settings::axes::bin_width;
        std::vector<double> shared(pairs.size());
        shared[0] = pairs[0].value; // the self-correlations
        for (int i = 1; i < static_cast<int>(pairs.size()); ++i) {
            double count = pairs[i].value, offset = pairs[i].bin_center/width - count*i;
            shared[i-1] += (count/12 - offset)/2;
            shared[i] += count*11/12;
            if (i+1 < static_cast<int>(pairs.size())) {shared[i+1] += (count/12 + offset)/2;}
        }
        for (int i = 0; i < static_cast<int>(pairs.size()); ++i) {pairs[i] = {shared[i], shared[i]*i*width};}
    }
}

HistogramManagerMTSolventDensity::~HistogramManagerMTSolventDensity() = default;

std::unique_ptr<DistanceHistogram> HistogramManagerMTSolventDensity::calculate() {
    return calculate_all();
}

std::unique_ptr<IScatteringModel> HistogramManagerMTSolventDensity::calculate_all() {
    logging::log("HistogramManagerMTSolventDensity::calculate: starting calculation");

    auto density = solvent::SolventDensity::create(this->protein, settings::exv::solvent_spacing);

    // the form factors carry the scattering lengths of the atoms, so they must have unit weight
    auto data_a = detail::factory::construct_from_atoms<true>(this->protein);
    for (auto& a : data_a) {a.set_weights(1);}

    int classes = static_cast<int>(data_a.size());
    distance_calculator::HistogramStore<true> store(detail::required_bin_count(data_a), classes);
    int aa = store.allocate_3d(), aw = store.allocate_2d(), ww = store.allocate_1d(); // there are no waters, so aw and ww stay empty
    distance_calculator::Calculator<true, UNIT_WEIGHTS> calculator(store);
    calculator.enqueue_calculate_self(data_a, aa);

    // the solvent terms run on the calling thread, overlapping with the jobs above
    solvent::SolventScattering solvent(density);
    solvent::AtomSolventScattering atom_solvent(data_a, density);
    calculator.run();

    auto atomic = detail::export_distributions<true, true>(store, aa, aw, ww);
    for (int i = 0; i < classes; ++i) {
        for (int j = i; j < classes; ++j) {share_bins({atomic.p_aa.begin(i, j), atomic.p_aa.end(i, j)});}
    }
    share_bins({atomic.p_tot.begin(), atomic.p_tot.end()});
    return std::make_unique<ScatteringModelSolventDensity>(
        Distribution3D<Shape::Triangular>(std::move(atomic.p_aa)),
        Distribution2D(std::move(atomic.p_aw)),
        Distribution1D(std::move(atomic.p_ww)),
        std::move(atomic.self_aa),
        atomic.self_ww,
        std::move(atomic.p_tot),
        std::move(atom_solvent),
        std::move(solvent)
    );
}
