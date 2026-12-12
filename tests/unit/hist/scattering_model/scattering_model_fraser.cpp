#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <constants/Constants.h>
#include <data/Body.h>
#include <data/Molecule.h>
#include <form_factor/ExvFormFactor.h>
#include <form_factor/lookup/ExvTableManager.h>
#include <form_factor/lookup/FormFactorManager.h>
#include <form_factor/xray/XrayFormFactor.h>
#include <hist/histogram_manager/HistogramManagerMTFFExplicit.h>
#include <hist/scattering_model/ScatteringModelFraser.h>
#include <settings/All.h>

#include <support/hist_test_helper.h>

using namespace ausaxs;
using namespace ausaxs::data;

TEST_CASE("ScatteringModelFraser::debye_transform") {
    settings::molecule::implicit_hydrogens = false;
    auto ff_C = form_factor::xray::raw::get(form_factor::form_factor_t::C);
    auto ff_w = form_factor::xray::raw::get(form_factor::form_factor_t::WATER);
    auto ff_Cx = form_factor::ExvTableManager::get_current_exv_form_factor_set().get(form_factor::form_factor_t::C);
    const auto& q_axis = constants::axes::q_vals;
    std::vector<double> Iq_exp(q_axis.size(), 0);
    auto d = SimpleCube::d;

    SECTION("no water") {
        std::vector<AtomFF> b1 = {AtomFF({-1, -1, -1}, form_factor::form_factor_t::C), AtomFF({-1, 1, -1}, form_factor::form_factor_t::C)};
        std::vector<AtomFF> b2 = {AtomFF({ 1, -1, -1}, form_factor::form_factor_t::C), AtomFF({ 1, 1, -1}, form_factor::form_factor_t::C)};
        std::vector<AtomFF> b3 = {AtomFF({-1, -1,  1}, form_factor::form_factor_t::C), AtomFF({-1, 1,  1}, form_factor::form_factor_t::C)};
        std::vector<AtomFF> b4 = {AtomFF({ 1, -1,  1}, form_factor::form_factor_t::C), AtomFF({ 1, 1,  1}, form_factor::form_factor_t::C)};
        std::vector<AtomFF> b5 = {AtomFF({ 0,  0,  0}, form_factor::form_factor_t::C)};
        std::vector<Body> a = {Body(b1), Body(b2), Body(b3), Body(b4), Body(b5)};
        DebugMolecule protein(a);

        set_unity_charge(protein);
        double Z = protein.get_volume_grid()*constants::charge::density::water/9;
        protein.set_volume_scaling(1./Z);

        for (int q = 0; q < static_cast<int>(q_axis.size()); ++q) {
            double aasum = 
                9 + 
                16*std::sin(q_axis[q]*d[1])/(q_axis[q]*d[1]) +
                24*std::sin(q_axis[q]*d[2])/(q_axis[q]*d[2]) + 
                24*std::sin(q_axis[q]*d[3])/(q_axis[q]*d[3]) + 
                8 *std::sin(q_axis[q]*d[4])/(q_axis[q]*d[4]);

            Iq_exp[q] += aasum*std::pow(ff_C.evaluate(q_axis[q]), 2);
            Iq_exp[q] -= 2*aasum*ff_C.evaluate(q_axis[q])*ff_Cx.evaluate(q_axis[q]);
            Iq_exp[q] += aasum*std::pow(ff_Cx.evaluate(q_axis[q]), 2);
        }

        form_factor::manager::use_form_factors(protein);

        auto Iq = hist::HistogramManagerMTFFExplicit<false>(&protein).calculate_all()->debye_transform();
        REQUIRE(compare_hist(Iq_exp, Iq.get_intensity()));
    }

    SECTION("with water") {
        std::vector<AtomFF> b1 = {AtomFF({-1, -1, -1}, form_factor::form_factor_t::C), AtomFF({-1, 1, -1}, form_factor::form_factor_t::C)};
        std::vector<AtomFF> b2 = {AtomFF({ 1, -1, -1}, form_factor::form_factor_t::C), AtomFF({ 1, 1, -1}, form_factor::form_factor_t::C)};
        std::vector<AtomFF> b3 = {AtomFF({-1, -1,  1}, form_factor::form_factor_t::C), AtomFF({-1, 1,  1}, form_factor::form_factor_t::C)};
        std::vector<AtomFF> b4 = {AtomFF({ 1, -1,  1}, form_factor::form_factor_t::C), AtomFF({ 1, 1,  1}, form_factor::form_factor_t::C)};
        std::vector<Water> w = {Water({0,  0,  0})};
        std::vector<Body> a = {Body(b1, w), Body(b2), Body(b3), Body(b4)};
        DebugMolecule protein(a);

        set_unity_charge(protein);
        double Z = protein.get_volume_grid()*constants::charge::density::water/8;
        protein.set_volume_scaling(1./Z);

        for (int q = 0; q < static_cast<int>(q_axis.size()); ++q) {
            double awsum = 8*std::sin(q_axis[q]*d[1])/(q_axis[q]*d[1]);
            double aasum = 
                8 + 
                24*std::sin(q_axis[q]*d[2])/(q_axis[q]*d[2]) + 
                24*std::sin(q_axis[q]*d[3])/(q_axis[q]*d[3]) + 
                8*std::sin(q_axis[q]*d[4])/(q_axis[q]*d[4]);

            Iq_exp[q] += aasum*std::pow(ff_C.evaluate(q_axis[q]), 2);                 // + aa
            Iq_exp[q] -= 2*aasum*ff_C.evaluate(q_axis[q])*ff_Cx.evaluate(q_axis[q]);  // -2ax
            Iq_exp[q] += aasum*std::pow(ff_Cx.evaluate(q_axis[q]), 2);                // + xx
            Iq_exp[q] += 2*awsum*ff_C.evaluate(q_axis[q])*ff_w.evaluate(q_axis[q]);   // +2aw
            Iq_exp[q] -= 2*awsum*ff_w.evaluate(q_axis[q])*ff_Cx.evaluate(q_axis[q]);  // -2wx
            Iq_exp[q] += 1*std::pow(ff_w.evaluate(q_axis[q]), 2);                     // + ww

        }
        form_factor::manager::use_form_factors(protein);
        auto Iq = hist::HistogramManagerMTFFExplicit<false>(&protein).calculate_all()->debye_transform();
        REQUIRE(compare_hist(Iq_exp, Iq.get_intensity()));
    }

    SECTION("real scalings") {
        std::vector<AtomFF> b1 = {AtomFF({-1, -1, -1}, form_factor::form_factor_t::C), AtomFF({-1, 1, -1}, form_factor::form_factor_t::C)};
        std::vector<AtomFF> b2 = {AtomFF({ 1, -1, -1}, form_factor::form_factor_t::C), AtomFF({ 1, 1, -1}, form_factor::form_factor_t::C)};
        std::vector<AtomFF> b3 = {AtomFF({-1, -1,  1}, form_factor::form_factor_t::C), AtomFF({-1, 1,  1}, form_factor::form_factor_t::C)};
        std::vector<AtomFF> b4 = {AtomFF({ 1, -1,  1}, form_factor::form_factor_t::C), AtomFF({ 1, 1,  1}, form_factor::form_factor_t::C)};
        std::vector<Water> w = {Water({0,  0,  0})};
        std::vector<Body> a = {Body(b1, w), Body(b2), Body(b3), Body(b4)};
        Molecule protein(a);

        for (int q = 0; q < static_cast<int>(q_axis.size()); ++q) {
            double awsum = 8*std::sin(q_axis[q]*d[1])/(q_axis[q]*d[1]);
            double aasum = 
                8 + 
                24*std::sin(q_axis[q]*d[2])/(q_axis[q]*d[2]) + 
                24*std::sin(q_axis[q]*d[3])/(q_axis[q]*d[3]) + 
                8*std::sin(q_axis[q]*d[4])/(q_axis[q]*d[4]);

            Iq_exp[q] += aasum*std::pow(ff_C.evaluate(q_axis[q]), 2);                 // + aa
            Iq_exp[q] -= 2*aasum*ff_C.evaluate(q_axis[q])*ff_Cx.evaluate(q_axis[q]);  // -2ax
            Iq_exp[q] += aasum*std::pow(ff_Cx.evaluate(q_axis[q]), 2);                // + xx
            Iq_exp[q] += 2*awsum*ff_C.evaluate(q_axis[q])*ff_w.evaluate(q_axis[q]);   // +2aw
            Iq_exp[q] -= 2*awsum*ff_w.evaluate(q_axis[q])*ff_Cx.evaluate(q_axis[q]);  // -2wx
            Iq_exp[q] += 1*std::pow(ff_w.evaluate(q_axis[q]), 2);                     // + ww
        }
        form_factor::manager::use_form_factors(protein);
        auto Iq = hist::HistogramManagerMTFFExplicit<false>(&protein).calculate_all()->debye_transform();
        REQUIRE(compare_hist(Iq_exp, Iq.get_intensity()));
    }
}

// With a single atomic species every partial profile is one form factor product times a common distance sum,
// so each profile can be converted into any other by dividing out its form factors and multiplying in the swapped ones.
// This pins the relative normalization of the excluded volume terms without needing the distance sums themselves.
TEST_CASE("ScatteringModelFraser: exv term normalization") {
    settings::general::verbose = false;
    settings::molecule::implicit_hydrogens = false;
    auto ff_C  = form_factor::xray::raw::get(form_factor::form_factor_t::C);
    auto ff_Cx = form_factor::ExvTableManager::get_current_exv_form_factor_set().get(form_factor::form_factor_t::C);

    std::vector<AtomFF> b1 = {AtomFF({-1, -1, -1}, form_factor::form_factor_t::C), AtomFF({-1, 1, -1}, form_factor::form_factor_t::C)};
    std::vector<AtomFF> b2 = {AtomFF({ 1, -1, -1}, form_factor::form_factor_t::C), AtomFF({ 1, 1, -1}, form_factor::form_factor_t::C)};
    std::vector<AtomFF> b3 = {AtomFF({-1, -1,  1}, form_factor::form_factor_t::C), AtomFF({-1, 1,  1}, form_factor::form_factor_t::C)};
    std::vector<AtomFF> b4 = {AtomFF({ 1, -1,  1}, form_factor::form_factor_t::C), AtomFF({ 1, 1,  1}, form_factor::form_factor_t::C)};
    std::vector<Water> w = {Water({0, 0, 0})};
    std::vector<Body> a = {Body(b1, w), Body(b2), Body(b3), Body(b4)};
    Molecule protein(a);

    form_factor::manager::use_form_factors(protein);

    auto hist_data = hist::HistogramManagerMTFFExplicit<false>(&protein).calculate_all();
    auto* hist = static_cast<hist::ScatteringModelFraser*>(hist_data.get());
    auto aa = hist->get_profile_aa();
    auto ax = hist->get_profile_ax();
    auto xx = hist->get_profile_xx();
    auto aw = hist->get_profile_aw();
    auto wx = hist->get_profile_wx();

    int q0 = constants::axes::q_axis.get_bin(settings::axes::qmin);
    for (int i = 0; i < aa.size(); ++i) {
        double q = constants::axes::q_vals[q0+i];
        double fC = ff_C.evaluate(q), fCx = ff_Cx.evaluate(q);

        // aa = S_aa*fC^2, ax = S_aa*2*fC*fCx  =>  both orderings of the (atom, atom-exv) pairing
        REQUIRE_THAT(ax[i], Catch::Matchers::WithinRel(aa[i]*2*fCx/fC, 1e-6));

        // xx = S_aa*fCx^2
        REQUIRE_THAT(xx[i], Catch::Matchers::WithinRel(aa[i]*std::pow(fCx/fC, 2), 1e-6));

        // aw = 2*S_aw*fC*fw, wx = 2*S_aw*fw*fCx  =>  the factor 2 of the two pair orderings must match the one in
        // aw, and the water carries no exv of its own, so only the atomic exv form factor enters
        REQUIRE_THAT(wx[i], Catch::Matchers::WithinRel(aw[i]*fCx/fC, 1e-6));
    }
}

TEST_CASE("ScatteringModelFraser::get_profile") {
    settings::general::verbose = false;

    data::Molecule protein("tests/files/2epe.pdb");
    form_factor::manager::use_form_factors(protein);
    auto hist_data = hist::HistogramManagerMTFFExplicit<false>(&protein).calculate_all();
    auto* hist = static_cast<hist::ScatteringModelFraser*>(hist_data.get());
    auto Iq = hist->debye_transform();
    auto profile_sum = 
          hist->get_profile_ww() - hist->get_profile_wx() + hist->get_profile_xx()
        + hist->get_profile_aw() - hist->get_profile_ax() + hist->get_profile_aa();
    REQUIRE(Iq.size() == profile_sum.size());
    for (int i = 0; i < Iq.size(); ++i) {
        REQUIRE_THAT(Iq[i], Catch::Matchers::WithinRel(profile_sum[i], 1e-3));
    }
}
