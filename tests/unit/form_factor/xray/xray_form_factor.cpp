#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <form_factor/ExvFormFactor.h>
#include <form_factor/FormFactorInfo.h>
#include <form_factor/xray/XrayFormFactor.h>
#include <form_factor/xray/XrayFormFactorTable.h>

#include <cmath>

using namespace ausaxs;
using namespace form_factor;
using Catch::Matchers::WithinAbs;

TEST_CASE("AtomicFormFactor::constructor") {
    SECTION("5-Gaussian approximation") {
        std::array<double, 5> a = {1.0, 2.0, 3.0, 4.0, 5.0};
        std::array<double, 5> b = {0.1, 0.2, 0.3, 0.4, 0.5};
        double c = 0.5;
        
        xray::AtomicFormFactor ff(a, b, c);
        CHECK_THAT(ff.I0(), Catch::Matchers::WithinAbs(15.5, 1e-10));
    }

    SECTION("ExvFormFactor conversion") {
        auto exv = factory::construct_exv_form_factor(10.0);
        xray::AtomicFormFactor ff(std::move(exv));
        CHECK(ff.I0() > 0);
    }
}

TEST_CASE("AtomicFormFactor::evaluate") {
    SECTION("at q = 0") {
        std::array<double, 5> a = {1.0, 2.0, 3.0, 4.0, 5.0};
        std::array<double, 5> b = {0.1, 0.2, 0.3, 0.4, 0.5};
        double c = 0.5;
        
        xray::AtomicFormFactor ff(a, b, c);
        CHECK_THAT(ff.evaluate(0), Catch::Matchers::WithinAbs(15.5, 1e-6));
    }

    SECTION("at non-zero q") {
        std::array<double, 5> a = {1.0, 2.0, 3.0, 4.0, 5.0};
        std::array<double, 5> b = {0.1, 0.2, 0.3, 0.4, 0.5};
        double c = 0.5;
        
        xray::AtomicFormFactor ff(a, b, c);
        double result = ff.evaluate(0.1);
        CHECK(result > 0);
        CHECK(result < 15.5);
    }

    SECTION("decreases with q") {
        std::array<double, 5> a = {1.0, 2.0, 3.0, 4.0, 5.0};
        std::array<double, 5> b = {0.1, 0.2, 0.3, 0.4, 0.5};
        double c = 0.5;
        
        xray::AtomicFormFactor ff(a, b, c);
        double q1 = ff.evaluate(0.1);
        double q2 = ff.evaluate(0.5);
        double q3 = ff.evaluate(1.0);
        
        CHECK(q1 > q2);
        CHECK(q2 > q3);
    }
}

TEST_CASE("FormFactor::xray::raw") {
    SECTION("get hydrogen form factor") {
        const xray::FormFactor& ff = xray::raw::get(form_factor_t::H);
        CHECK(ff.I0() > 0);
        CHECK(ff.evaluate(0) > 0);
    }

    SECTION("get carbon form factor") {
        const xray::FormFactor& ff = xray::raw::get(form_factor_t::C);
        CHECK(ff.I0() > 0);
        CHECK(ff.evaluate(0) > 0);
    }

    SECTION("get nitrogen form factor") {
        const xray::FormFactor& ff = xray::raw::get(form_factor_t::N);
        CHECK(ff.I0() > 0);
        CHECK(ff.evaluate(0) > 0);
    }

    SECTION("get oxygen form factor") {
        const xray::FormFactor& ff = xray::raw::get(form_factor_t::O);
        CHECK(ff.I0() > 0);
        CHECK(ff.evaluate(0) > 0);
    }

    SECTION("get sulfur form factor") {
        const xray::FormFactor& ff = xray::raw::get(form_factor_t::S);
        CHECK(ff.I0() > 0);
        CHECK(ff.evaluate(0) > 0);
    }

    SECTION("get excluded volume form factor") {
        const xray::FormFactor& ff = xray::raw::get(form_factor_t::EXCLUDED_VOLUME);
        CHECK(ff.I0() > 0);
        CHECK(ff.evaluate(0) > 0);
    }

    SECTION("get form factor by type") {
        const xray::FormFactor& ff = xray::raw::get(form_factor_t::C);
        CHECK(ff.I0() > 0);
        CHECK(ff.evaluate(0) > 0);
    }
}

TEST_CASE("FormFactor::comparison with normalized") {
    SECTION("raw form factors are not normalized to 1") {
        const xray::FormFactor& ff_h = xray::raw::get(form_factor_t::H);
        const xray::FormFactor& ff_c = xray::raw::get(form_factor_t::C);
        const xray::FormFactor& ff_n = xray::raw::get(form_factor_t::N);
        const xray::FormFactor& ff_o = xray::raw::get(form_factor_t::O);
        
        CHECK(ff_h.evaluate(0) != 1.0);
        CHECK(ff_c.evaluate(0) != 1.0);
        CHECK(ff_n.evaluate(0) != 1.0);
        CHECK(ff_o.evaluate(0) != 1.0);
        
        CHECK(ff_h.evaluate(0) > 0);
        CHECK(ff_c.evaluate(0) > 0);
        CHECK(ff_n.evaluate(0) > 0);
        CHECK(ff_o.evaluate(0) > 0);
    }
}

TEST_CASE("FormFactor::xray::groups") {
    using namespace xray;
    auto sinc = [] (double x) {return std::sin(x)/x;};

    SECTION("q = 0 values are the summed electron counts") {
        for (int i = start_index_for_explicit_exv(); i < total_ff_count; ++i) {
            auto type = static_cast<form_factor_t>(i);
            INFO("form factor " << to_string(type));
            CHECK_THAT(raw::get(type).I0(), Catch::Matchers::WithinRel(constants::charge::nuclear::get_charge(type) - get_info(type).charge, 1e-3));
        }
    }

    SECTION("groups are built from the atomic form factors of their atoms") {
        const AtomicFormFactor c(coefficients::C), h(coefficients::H);
        for (double q : {0.1, 0.5, 1., 2.}) {
            CHECK_THAT(raw::get(form_factor_t::CH3).evaluate(q), WithinAbs(c.evaluate(q) + 3*h.evaluate(q)*sinc(q*group::bond::CH3), 1e-12));
        }
    }

    SECTION("self-term equals the squared amplitude for single atoms") {
        for (auto type : {form_factor_t::EXCLUDED_VOLUME, form_factor_t::H, form_factor_t::C, form_factor_t::N, form_factor_t::O, form_factor_t::S, form_factor_t::OTHER}) {
            const auto& ff = raw::get(type);
            CHECK_THAT(ff.evaluate_self(1), WithinAbs(ff.evaluate(1)*ff.evaluate(1), 1e-12));
        }
    }

    SECTION("self-term of a group exceeds the squared amplitude") {
        // the difference is the variance of the amplitude over the orientations of the hydrogens, which is zero only at q = 0
        for (auto type : {form_factor_t::CH, form_factor_t::CH2, form_factor_t::CH3, form_factor_t::NH, form_factor_t::NH2, form_factor_t::NH3, form_factor_t::OH, form_factor_t::SH, form_factor_t::WATER}) {
            const auto& ff = raw::get(type);
            INFO("form factor " << to_string(type));
            CHECK_THAT(ff.evaluate_self(0), WithinAbs(ff.I0()*ff.I0(), 1e-9));
            for (double q : {0.5, 1., 2., 5.}) {
                CHECK(ff.evaluate(q)*ff.evaluate(q) < ff.evaluate_self(q));
            }
        }
    }
}

// The five-Gaussian fits to the atomic groups which were used before the groups were built from their heavy atom and hydrogens.
// Grudinin, Garkavenko, & Kazennov, https://doi.org/10.1107/s2059798317005745
// These published values do not reproduce the curves Pepsi-SAXS itself computes from them, so they are only a rough reference.
namespace grudinin {
    using namespace form_factor::xray::coefficients;

    constexpr FiveGaussian CH_sp3      {.a = { 2.909530, 0.485267, 1.516151,  0.206905,  1.541626}, .b = s_to_q({13.933084,  23.221524,  41.990403,   4.974183,  0.679266}), .c =   0.337670};
    constexpr FiveGaussian CH2_sp3     {.a = { 3.275723, 0.870037, 1.534606,  0.395078,  1.544562}, .b = s_to_q({13.408502,  23.785175,  41.922444,   5.019072,  0.724439}), .c =   0.377096};
    constexpr FiveGaussian CH3_sp3     {.a = { 3.681341, 1.228691, 1.549320,  0.574033,  1.554377}, .b = s_to_q({13.026207,  24.131974,  41.869426,   4.984373,  0.765769}), .c =   0.409294};
    constexpr FiveGaussian OH_alc      {.a = { 0.456221, 3.219608, 0.812773,  2.666928,  1.380927}, .b = s_to_q({21.503498,  13.397134,  34.547137,   5.826620,  0.412902}), .c =   0.463202};
    constexpr FiveGaussian NH          {.a = { 1.650531, 0.429639, 2.144736,  1.851894,  1.408921}, .b = s_to_q({10.603730,   6.987283,  29.939901,  10.573859,  0.611678}), .c =   0.510589};
    constexpr FiveGaussian NH2         {.a = { 1.904157, 1.942536, 2.435585,  0.730512,  1.379728}, .b = s_to_q({10.803702,  10.792421,  29.610479,   6.847755,  0.709687}), .c =   0.603738};
    constexpr FiveGaussian NH3_plus    {.a = { 1.882162, 1.933200, 2.465843,  0.927311,  1.190889}, .b = s_to_q({10.975157,  10.956008,  29.208572,   6.663555,  0.843650}), .c =   0.597322};
    constexpr FiveGaussian SH          {.a = { 0.570042, 6.337416, 1.641643,  5.398549,  1.527982}, .b = s_to_q({11.447986,   1.197657,  55.401032,  22.420955,  2.356552}), .c =   1.523944};
}

TEST_CASE("FormFactor::xray::raw: groups roughly reproduce the legacy Grudinin fits") {
    std::vector<std::pair<form_factor_t, xray::coefficients::FiveGaussian>> legacy = {
        {form_factor_t::CH,  grudinin::CH_sp3},
        {form_factor_t::CH2, grudinin::CH2_sp3},
        {form_factor_t::CH3, grudinin::CH3_sp3},
        {form_factor_t::OH,  grudinin::OH_alc},
        {form_factor_t::NH,  grudinin::NH},
        {form_factor_t::NH2, grudinin::NH2},
        {form_factor_t::NH3, grudinin::NH3_plus},
        {form_factor_t::SH,  grudinin::SH}
    };

    // the difference grows with q; CH3 is furthest off, at 7.4% at q = 1
    std::vector<std::pair<double, double>> tolerances = {{0.1, 0.005}, {0.3, 0.01}, {0.5, 0.025}, {0.7, 0.05}, {1.0, 0.1}};
    for (const auto& [type, coefficients] : legacy) {
        INFO("form factor " << to_string(type));
        xray::AtomicFormFactor old_ff(coefficients);
        const auto& new_ff = xray::raw::get(type);

        CHECK_THAT(new_ff.I0(), Catch::Matchers::WithinRel(old_ff.I0(), 1e-4));
        for (const auto& [q, tolerance] : tolerances) {
            INFO("q = " << q);
            CHECK_THAT(new_ff.evaluate(q), Catch::Matchers::WithinRel(old_ff.evaluate(q), tolerance));
        }
    }
}
