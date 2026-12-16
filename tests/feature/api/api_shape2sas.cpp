#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <api/api_shape2sas.h>
#include <settings/ExvSettings.h>
#include <settings/HistogramSettings.h>
#include <settings/MoleculeSettings.h>
#include <utility/Random.h>

#include <cmath>
#include <numeric>
#include <random>
#include <vector>

using namespace ausaxs;

struct PointHistogram {
    std::vector<double> axis, counts;
};

static PointHistogram point_histogram(const std::vector<double>& x, const std::vector<double>& y, const std::vector<double>& z, const std::vector<double>& w) {
    double *counts = nullptr, *axis = nullptr;
    int n_bins = 0, status = -1;
    shape2sas_distance_histogram(x.data(), y.data(), z.data(), w.data(), static_cast<int>(x.size()), &counts, &axis, &n_bins, &status);
    REQUIRE(status == 0);
    return {{axis, axis + n_bins}, {counts, counts + n_bins}};
}

static std::vector<double> debye_transform(const PointHistogram& hist, const std::vector<double>& q) {
    std::vector<double> I(q.size());
    int status = -1;
    shape2sas_debye_transform(hist.axis.data(), hist.counts.data(), static_cast<int>(hist.axis.size()), q.data(), I.data(), static_cast<int>(q.size()), &status);
    REQUIRE(status == 0);
    return I;
}

TEST_CASE("shape2sas_distance_histogram: counts each pair once, without self-correlations") {
    // 3-4-5 triangle
    auto hist = point_histogram({0, 3, 0}, {0, 0, 4}, {0, 0, 0}, {1, 2, -3});
    double width = hist.axis[1];
    for (int i = 0; i < static_cast<int>(hist.axis.size()); ++i) {
        CHECK_THAT(hist.axis[i], Catch::Matchers::WithinAbs(i*width, 1e-9));
    }
    REQUIRE(hist.counts.size() == static_cast<std::size_t>(std::round(5/width)) + 1);
    CHECK_THAT(hist.counts[0], Catch::Matchers::WithinAbs(0, 1e-6));
    CHECK_THAT(hist.counts[std::round(3/width)], Catch::Matchers::WithinAbs(2, 1e-6));
    CHECK_THAT(hist.counts[std::round(4/width)], Catch::Matchers::WithinAbs(-3, 1e-6));
    CHECK_THAT(hist.counts[std::round(5/width)], Catch::Matchers::WithinAbs(-6, 1e-6));
}

TEST_CASE("shape2sas: the transformed histogram matches the direct Debye sum") {
    auto& rng = random::generator();
    std::uniform_real_distribution<double> pos(-20, 20), weight(0.5, 2);
    int N = 50;
    std::vector<double> x(N), y(N), z(N), w(N);
    for (int i = 0; i < N; ++i) {x[i] = pos(rng); y[i] = pos(rng); z[i] = pos(rng); w[i] = weight(rng);}
    std::vector<double> q = {0.5, 0, 0.01, 0.2, 1.5}; // in any order, and beyond the default q axis

    auto I = debye_transform(point_histogram(x, y, z, w), q);
    double I0 = 0;
    std::vector<double> expected(q.size(), 0);
    for (int i = 0; i < N; ++i) {
        for (int j = i+1; j < N; ++j) {
            double d = std::hypot(x[i]-x[j], y[i]-y[j], z[i]-z[j]);
            I0 += w[i]*w[j];
            for (unsigned int k = 0; k < q.size(); ++k) {expected[k] += w[i]*w[j]*(q[k] == 0 ? 1 : std::sin(q[k]*d)/(q[k]*d));}
        }
    }
    for (unsigned int k = 0; k < q.size(); ++k) {
        CHECK_THAT(I[k], Catch::Matchers::WithinAbs(expected[k], 5e-3*I0));
    }
}

TEST_CASE("shape2sas_distance_histogram: leaves the caller's settings untouched") {
    settings::exv::exv_method = settings::exv::ExvMethod::Fraser;
    settings::molecule::implicit_hydrogens = true;
    settings::hist::weighted_bins = settings::hist::WeightedBins::Value::Auto;

    auto hist = point_histogram({0, 0}, {0, 0}, {0, 5}, {1, 1});
    CHECK_THAT(std::accumulate(hist.counts.begin(), hist.counts.end(), 0.0), Catch::Matchers::WithinAbs(1, 1e-6));

    CHECK(settings::exv::exv_method == settings::exv::ExvMethod::Fraser);
    CHECK(settings::molecule::implicit_hydrogens == true);
    CHECK(settings::hist::weighted_bins->is_auto());
}
