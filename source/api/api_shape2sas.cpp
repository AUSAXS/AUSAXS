// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#include <api/api_shape2sas.h>

#include <api/ObjectStorage.h>
#include <data/Body.h>
#include <data/Molecule.h>
#include <hist/scattering_model/DistanceHistogram.h>
#include <math/ConstexprMath.h>
#include <settings/All.h>
#include <utility/MultiThreading.h>

#include <utility>
#include <vector>

using namespace ausaxs;
using namespace ausaxs::data;

namespace {
    // the settings the histogram needs, restored to the caller's values when it returns (or throws)
    struct PointHistogramScope {
        settings::exv::ExvMethod exv_method = settings::exv::exv_method;
        bool implicit_hydrogens = settings::molecule::implicit_hydrogens;
        settings::hist::WeightedBins weighted_bins = settings::hist::weighted_bins;

        PointHistogramScope() {
            settings::exv::exv_method = settings::exv::ExvMethod::None; // the weights are used as they are
            settings::molecule::implicit_hydrogens = false;
            settings::hist::weighted_bins = false;                      // equidistant bins
        }
        ~PointHistogramScope() {
            settings::exv::exv_method = exv_method;
            settings::molecule::implicit_hydrogens = implicit_hydrogens;
            settings::hist::weighted_bins = weighted_bins;
        }
    };

    struct _shape2sas_histogram_obj {
        std::vector<double> counts, axis;
    };
}

int shape2sas_distance_histogram(
    const double* x, const double* y, const double* z, const double* w, int n_points,
    double** counts, double** axis, int* n_bins,
    int* status
) {return execute_with_catch([&]() {
    PointHistogramScope scope;

    double self_correlation = 0;
    std::vector<Atom> atoms(n_points);
    for (int i = 0; i < n_points; ++i) {
        atoms[i] = Atom({x[i], y[i], z[i]}, w[i]);
        self_correlation += w[i]*w[i];
    }
    Molecule molecule({Body{atoms}});
    auto hist = molecule.get_total_histogram();

    // the histogram counts every ordered pair, with the self-correlations in the first bin
    _shape2sas_histogram_obj data{.counts = hist->get_weighted_counts(), .axis = hist->get_d_axis()};
    data.counts[0] -= self_correlation;
    for (auto& c : data.counts) {c /= 2;}

    std::size_t size = data.counts.size();
    while (1 < size && data.counts[size-1] == 0) {--size;}
    data.counts.resize(size);
    data.axis.resize(size);

    int data_id = api::ObjectStorage::register_object(std::move(data));
    auto* ref = api::ObjectStorage::get_object<_shape2sas_histogram_obj>(data_id);
    *counts = ref->counts.data();
    *axis = ref->axis.data();
    *n_bins = static_cast<int>(size);
    return data_id;
}, status);}

void shape2sas_debye_transform(
    const double* axis, const double* counts, int n_bins,
    const double* q, double* I, int n_q,
    int* status
) {execute_with_catch([&]() {
    auto* pool = utility::multi_threading::get_global_pool();
    pool->submit_blocks(0, n_q,
        [=] (int start, int end) {
            for (int i = start; i < end; ++i) {
                double sum = 0;
                for (int j = 0; j < n_bins; ++j) {
                    sum += counts[j]*math::sinc(q[i]*axis[j]);
                }
                I[i] = sum;
            }
        }
    ).wait();
}, status);}
