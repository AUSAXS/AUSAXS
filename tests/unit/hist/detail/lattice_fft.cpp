#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <hist/detail/LatticeFFT.h>
#include <hist/distribution/WeightedDistribution1D.h>
#include <math/Vector3.h>
#include <settings/GeneralSettings.h>

#include <array>
#include <cmath>
#include <vector>

using namespace ausaxs;
using namespace ausaxs::hist;

namespace {
    double total_count(const WeightedDistribution1D& p) {
        double sum = 0;
        for (int i = 0; i < p.size(); ++i) {sum += static_cast<double>(p.index(i).count);}
        return sum;
    }
}

// A filled 4x4x4 cube, small enough to count by hand: every ordered pair is counted exactly once, and the nearest
// neighbours land in the bin of the lattice spacing.
TEST_CASE("lattice::self_correlation: counts a small cube") {
    settings::general::verbose = false;

    std::vector<Vector3<int>> sites;
    for (int i = 0; i < 4; ++i) {
        for (int j = 0; j < 4; ++j) {
            for (int k = 0; k < 4; ++k) {
                sites.emplace_back(i, j, k);
            }
        }
    }

    auto lattice = hist::detail::lattice::self_correlation(sites, {2, 2, 2}, 1, 100);
    CHECK(total_count(lattice) == 64*63);

    // 3*4*4 adjacent pairs along each of the three axes, counted in both directions
    CHECK(lattice.index(2).count == 2*3*(3*4*4));
    CHECK(lattice.index(0).count == 0);
    CHECK(lattice.index(1).count == 0);
}

TEST_CASE("lattice::self_correlation: rectangular spacing") {
    std::vector<Vector3<int>> sites = {{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}, {1, 1, 1}};
    std::array<double, 3> spacing = {2, 3, 6};
    constexpr double inv_width = 100;
    auto lattice = hist::detail::lattice::self_correlation(sites, spacing, inv_width, 1000);

    std::vector<int> counts(1000, 0);
    std::vector<double> distances(1000, 0);
    for (const auto& a : sites) {
        for (const auto& b : sites) {
            if (&a == &b) {continue;}
            double r = std::hypot((a[0]-b[0])*spacing[0], (a[1]-b[1])*spacing[1], (a[2]-b[2])*spacing[2]);
            int bin = static_cast<int>(std::round(r*inv_width));
            ++counts[bin];
            distances[bin] += r;
        }
    }

    CHECK(total_count(lattice) == 20);
    for (int i = 0; i < lattice.size(); ++i) {
        INFO("bin " << i);
        CHECK(lattice.index(i).count == counts[i]);
        CHECK_THAT(lattice.index(i).bin_center, Catch::Matchers::WithinAbs(distances[i], 1e-10));
    }
}

TEST_CASE("lattice::self_correlation: long thin lattice") {
    std::vector<Vector3<int>> sites = {{0, 0, 0}, {50000, 0, 0}};
    auto lattice = hist::detail::lattice::self_correlation(sites, {0.0001, 0.0001, 0.0001}, 10, 100);
    CHECK(total_count(lattice) == 2);
    CHECK(lattice.index(50).count == 2);
    CHECK_THAT(lattice.index(50).bin_center, Catch::Matchers::WithinAbs(10, 1e-10));
}
