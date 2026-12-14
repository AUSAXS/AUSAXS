#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <hist/distribution/Distribution1D.h>
#include <hist/distribution/WeightedDistribution1D.h>
#include <settings/HistogramSettings.h>

using namespace ausaxs;

TEST_CASE("WeightedDistribution1D::WeightedDistribution1D") {
    SECTION("default constructor") {
        hist::WeightedDistribution1D dist;
        CHECK(dist.empty());
    }

    SECTION("size constructor") {
        hist::WeightedDistribution1D dist(10);
        CHECK(dist.size() == 10);
    }

    SECTION("from Distribution1D") {
        std::vector<double> data{1, 2, 3, 4, 5};
        hist::Distribution1D d1(data);
        hist::WeightedDistribution1D dist(d1);
        CHECK(dist.size() == 5);
        CHECK(dist.get_content(0) == 1);
        CHECK(dist.get_content(1) == 2);
        CHECK(dist.get_content(4) == 5);
    }

    SECTION("from vector") {
        std::vector<double> data{1, 2, 3, 4, 5};
        hist::WeightedDistribution1D dist(data);
        CHECK(dist.size() == 5);
        CHECK(dist.get_content(0) == 1);
        CHECK(dist.get_content(1) == 2);
        CHECK(dist.get_content(4) == 5);
    }
}

TEST_CASE("WeightedDistribution1D::get_content") {
    SECTION("vector") {
        hist::WeightedDistribution1D dist(5);
        dist.index(0).value = 1;
        dist.index(1).value = 2;
        dist.index(2).value = 3;
        
        auto content = dist.get_content();
        CHECK(content[0] == 1);
        CHECK(content[1] == 2);
        CHECK(content[2] == 3);
    }

    SECTION("indexed access") {
        hist::WeightedDistribution1D dist(5);
        dist.index(0).value = 1;
        dist.index(1).value = 2;
        dist.index(2).value = 3;
        
        CHECK(dist.get_content(0) == 1);
        CHECK(dist.get_content(1) == 2);
        CHECK(dist.get_content(2) == 3);
    }
}

TEST_CASE("WeightedDistribution1D::add_index") {
    hist::WeightedDistribution1D dist(10);
    hist::detail::WeightedEntry entry1(5, 1.5);
    hist::detail::WeightedEntry entry2(10, 3.0);
    
    dist.add_index(0, entry1);
    dist.add_index(1, entry2);
    
    CHECK(dist.get_content(0) == 5);
    CHECK(dist.get_content(1) == 10);
}

TEST_CASE("WeightedDistribution1D::as_vector") {
    hist::WeightedDistribution1D dist(5);
    dist.index(0).value = 1;
    dist.index(1).value = 2;
    dist.index(2).value = 3;
    
    auto vec = dist.as_vector();
    CHECK(vec[0] == 1);
    CHECK(vec[1] == 2);
    CHECK(vec[2] == 3);
}

TEST_CASE("WeightedDistribution1D::get_weighted_axis") {
    const double w = settings::axes::bin_width;
    SECTION("basic weighted axis") {
        hist::WeightedDistribution1D dist(10);
        dist.index(0).add<1>(0.0f, 1);
        dist.index(1).add<2>(static_cast<float>(1.2*w), 1);

        auto weighted_bins = dist.get_weighted_axis();
        REQUIRE_THAT(weighted_bins[0], Catch::Matchers::WithinAbs(0, 1e-6));
        REQUIRE_THAT(weighted_bins[1], Catch::Matchers::WithinAbs(1.2*w, 1e-6));
    }

    SECTION("empty bins should return default axis values") {
        hist::WeightedDistribution1D dist(5);
        auto weighted_bins = dist.get_weighted_axis();
        
        // For empty bins (count=0), should return the default bin center
        for (size_t i = 0; i < weighted_bins.size(); ++i) {
            double expected = static_cast<double>(i)*settings::axes::bin_width;
            REQUIRE_THAT(weighted_bins[i], Catch::Matchers::WithinAbs(expected, 1e-6));
        }
    }

    SECTION("the mean distance is weighted by the pair weights") {
        hist::WeightedDistribution1D dist(10);
        dist.index(2).add<1>(static_cast<float>(1.9*w), 1);
        dist.index(2).add<1>(static_cast<float>(2.3*w), 3);

        auto weighted_bins = dist.get_weighted_axis();
        REQUIRE_THAT(weighted_bins[2], Catch::Matchers::WithinAbs(2.2*w, 1e-6));
    }

    SECTION("signed weights that nearly cancel stay inside the bin") {
        hist::WeightedDistribution1D dist(10);
        dist.index(2).add<1>(static_cast<float>(1.6*w), 1);
        dist.index(2).add<1>(static_cast<float>(2.4*w), -0.999);

        auto weighted_bins = dist.get_weighted_axis();
        CHECK(1.5*w <= weighted_bins[2]);
        CHECK(weighted_bins[2] <= 2.5*w);
    }
}

TEST_CASE("WeightedDistribution1D::operator+=") {
    hist::WeightedDistribution1D dist1(5);
    hist::WeightedDistribution1D dist2(5);
    
    dist1.index(0).value = 1;
    dist1.index(1).value = 2;
    dist2.index(0).value = 3;
    dist2.index(1).value = 4;
    
    dist1 += dist2;
    CHECK(dist1.get_content(0) == 4);
    CHECK(dist1.get_content(1) == 6);
}

TEST_CASE("WeightedDistribution1D::operator-=") {
    hist::WeightedDistribution1D dist1(5);
    hist::WeightedDistribution1D dist2(5);
    
    dist1.index(0).value = 5;
    dist1.index(1).value = 6;
    dist2.index(0).value = 3;
    dist2.index(1).value = 4;
    
    dist1 -= dist2;
    CHECK(dist1.get_content(0) == 2);
    CHECK(dist1.get_content(1) == 2);
}
