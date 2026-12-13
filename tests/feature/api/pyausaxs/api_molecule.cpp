// Tests of the molecule_* and shape_* functions of the C API backing pyausaxs.

#include <api/ObjectStorage.h>
#include <api/api_pyausaxs.h>
#include <api/pyausaxs/api_settings.h>
#include <data/Molecule.h>
#include <hist/ScatteringProfile.h>
#include <hist/scattering_model/IScatteringModel.h>
#include <hist/scattering_model/amplitude/ScatteringAmplitude.h>
#include <math/Vector3.h>
#include <settings/HistogramSettings.h>
#include <utility/Random.h>

#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <random>
#include <string>
#include <vector>

using namespace ausaxs;

TEST_CASE("molecule_distance_histogram: UNKNOWN form factors with Fraser exv model") {
    // Create atoms without form factor information (like molecule_from_arrays does)
    std::array x = {0.0, 1.0, 0.0, 0.0, -1.0, 0.0, 0.0, 1.0, -1.0};
    std::array y = {0.0, 0.0, 1.0, 0.0, 0.0, -1.0, 0.0, 1.0, -1.0};
    std::array z = {0.0, 0.0, 0.0, 1.0, 0.0, 0.0, -1.0, 1.0, -1.0};
    std::array w = {1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0};
    int n_atoms = 9;

    int status = 0;

    // Create molecule from arrays
    int mol_id = molecule_from_arrays(x.data(), y.data(), z.data(), w.data(), n_atoms, &status);
    REQUIRE(status == 0);
    REQUIRE(mol_id >= 0);

    // Set problematic settings via C API
    set_setting("exv_model", "Fraser", &status);
    REQUIRE(status == 0);

    set_setting("N", "10", &status);
    set_setting("excluded_volume", "true", &status);
    set_setting("solvent_density", "true", &status);
    REQUIRE(status == 0);

    // This should fail when trying to create the histogram because Fraser ExV requires form factor info
    double *aa, *aw, *ww, *axis;
    int n_bins;
    molecule_distance_histogram(mol_id, &aa, &aw, &ww, &axis, &n_bins, &status);

    // We expect this to fail because the Fraser model requires form factor information
    REQUIRE(status != 0);

    char* error_msg = nullptr;
    int error_status = 0;
    get_last_error_msg(&error_msg, &error_status);
    REQUIRE(error_msg != nullptr);

    std::string error_str(error_msg);
    CHECK(error_str.find("UNKNOWN form factor") != std::string::npos);
}

// end-to-end: with non-default settings, the profile functions without q values lie on get_q_axis, and each returns the profile of the
// molecule's own scattering model or amplitude. The values themselves are verified by the tests of the core library.
TEST_CASE("profile functions with user settings") {
    int status = 1;
    int mol = molecule_from_file("tests/files/2epe.pdb", &status);
    REQUIRE(status == 0);
    molecule_hydrate(mol, &status);
    REQUIRE(status == 0);
    for (auto [key, value] : std::array<std::array<const char*, 2>, 3>{{{"exv_model", "fraser"}, {"qmin", "0.05"}, {"qmax", "0.4"}}}) {
        set_setting(key, value, &status);
        REQUIRE(status == 0);
    }

    // the references are taken first, since the raw profiles rebuild the histogram manager with their own settings
    std::array<double, 3> centre = {50, 0, 0};
    auto& molecule = api::ObjectStorage::get<data::Molecule>(mol, "molecule");
    auto I_ref = molecule.get_histogram()->debye_transform();
    auto q_ref = I_ref.get_axis().as_vector();
    auto A_centroid_ref = molecule.get_scattering_amplitude()->evaluate(q_ref);
    auto A_centre_ref = molecule.get_scattering_amplitude()->evaluate(q_ref, Vector3<double>(centre[0], centre[1], centre[2]));

    const double* q;
    int n = 0;
    get_q_axis(&q, &n, &status);
    REQUIRE(status == 0);
    REQUIRE(n == static_cast<int>(q_ref.size()));
    for (int k = 0; k < n; ++k) {CHECK_THAT(q[k], Catch::Matchers::WithinRel(q_ref[k], 1e-12));}
    std::vector<double> q_user(q, q + n);

    auto check = [n] (const double* profile, int n_profile, const std::vector<double>& ref) {
        REQUIRE(n_profile == n);
        for (int k = 0; k < n; ++k) {CHECK_THAT(profile[k], Catch::Matchers::WithinRel(ref[k], 1e-6));}
    };

    double *I, *A, *I_beta, *A_beta;
    int n_out = 0;
    molecule_debye(mol, &I, &n_out, &status);
    REQUIRE(status == 0);
    check(I, n_out, I_ref.get_intensity());

    molecule_amplitude_centroid(mol, &A, &n_out, &status);
    REQUIRE(status == 0);
    check(A, n_out, A_centroid_ref);
    std::vector<double> A_user(n);
    molecule_amplitude_centroid_userq(mol, q_user.data(), A_user.data(), n, &status);
    REQUIRE(status == 0);
    check(A_user.data(), n, A_centroid_ref);

    molecule_amplitude(mol, centre.data(), &A, &n_out, &status);
    REQUIRE(status == 0);
    check(A, n_out, A_centre_ref);
    molecule_amplitude_userq(mol, centre.data(), q_user.data(), A_user.data(), n, &status);
    REQUIRE(status == 0);
    check(A_user.data(), n, A_centre_ref);

    molecule_beta_centroid(mol, &I_beta, &A_beta, &n_out, &status);
    REQUIRE(status == 0);
    check(I_beta, n_out, I_ref.get_intensity());
    check(A_beta, n_out, A_centroid_ref);
    molecule_beta(mol, centre.data(), &I_beta, &A_beta, &n_out, &status);
    REQUIRE(status == 0);
    check(I_beta, n_out, I_ref.get_intensity());
    check(A_beta, n_out, A_centre_ref);

    // the raw and exact profiles follow other paths; only their axis is checked here
    molecule_debye_raw(mol, &I, &n_out, &status);
    REQUIRE(status == 0);
    CHECK(n_out == n);
    molecule_debye_exact(mol, &I, &n_out, &status);
    REQUIRE(status == 0);
    CHECK(n_out == n);
}

TEST_CASE("molecule_distance_histogram_raw: weight products without excluded volume") {
    // signed weights, so a subtracted excluded volume or a dropped self-term cannot cancel out
    std::vector<double> x, y, z, w;
    double w_sum = 0;
    for (int i = 0; i < 60; ++i) {
        x.emplace_back(9*std::sin(1.7*i)); y.emplace_back(6*std::cos(0.9*i)); z.emplace_back(0.5*i - 15); w.emplace_back(1.5*std::sin(2.3*i) + 0.5);
        w_sum += w.back();
    }
    int status = 1;
    int mol = molecule_from_arrays(x.data(), y.data(), z.data(), w.data(), static_cast<int>(x.size()), &status);
    REQUIRE(status == 0);

    // Fraser cannot evaluate these atoms at all since they carry no form factor, but the raw histogram never uses it
    std::string exv = GENERATE("simple", "none", "fraser");
    set_setting("exv_model", exv.c_str(), &status);
    REQUIRE(status == 0);

    double *counts, *axis;
    int n_bins = 0;
    molecule_distance_histogram_raw(mol, &counts, &axis, &n_bins, &status);
    REQUIRE(status == 0);
    REQUIRE(n_bins > 0);

    double total = 0;
    for (int i = 0; i < n_bins; ++i) {total += counts[i];}
    CHECK_THAT(total, Catch::Matchers::WithinRel(w_sum*w_sum, 1e-6)); // the histogram kernels take the weights in single precision
    CHECK(axis[0] == 0);
}

// raw profiles must hold at any q: a protein with random weights, compared with the direct sum up to q = 10. Proteins are disordered
// enough for unweighted bins in the SAXS range, but not this far beyond it.
TEST_CASE("molecule_debye_raw_userq: accurate at high q") {
    int status = 1;
    int pdb = pdb_read("tests/files/2epe.pdb", &status);
    REQUIRE(status == 0);
    int *serial, *res_seq;
    const char **name, **alt_name, **res_name, **i_code, **element, **charge;
    const char* chain_id;
    double *px, *py, *pz, *occupancy, *b_factor;
    int n_atoms = 0;
    pdb_get_data(pdb, &serial, &name, &alt_name, &res_name, &chain_id, &res_seq, &i_code, &px, &py, &pz, &occupancy, &b_factor, &element, &charge, &n_atoms, &status);
    REQUIRE(status == 0);

    auto& rng = random::generator();
    std::uniform_real_distribution<double> weight(0, 1);
    std::vector<double> x(px, px + n_atoms), y(py, py + n_atoms), z(pz, pz + n_atoms), w(n_atoms);
    for (auto& wi : w) {wi = weight(rng);}
    int mol = molecule_from_arrays(x.data(), y.data(), z.data(), w.data(), n_atoms, &status);
    REQUIRE(status == 0);
    settings::hist::weighted_bins = settings::hist::WeightedBins::Value::Auto;

    std::vector<double> q(100), I(q.size());
    for (unsigned int k = 0; k < q.size(); ++k) {q[k] = 0.1 + 0.1*k;}
    molecule_debye_raw_userq(mol, q.data(), I.data(), static_cast<int>(q.size()), &status);
    REQUIRE(status == 0);
    CHECK(settings::hist::weighted_bins->is_auto());

    std::vector<double> expected(q.size());
    molecule_debye_exact_userq(mol, q.data(), expected.data(), static_cast<int>(q.size()), &status);
    REQUIRE(status == 0);
    for (unsigned int k = 0; k < q.size(); ++k) {
        CHECK_THAT(I[k], Catch::Matchers::WithinRel(expected[k], 0.03)); // the tolerance of SasView's own comparison
    }
}

TEST_CASE("object ids: an object of the wrong type is refused") {
    // an id is just an int from the caller, so it can name any stored object; reading it as the wrong type aborts or segfaults the host
    int status = 0;
    int mol = molecule_from_file("tests/files/2epe.pdb", &status);
    REQUIRE(status == 0);
    int pdb = pdb_read("tests/files/2epe.pdb", &status);
    REQUIRE(status == 0);
    int data = data_read("tests/files/2epe.dat", &status);
    REQUIRE(status == 0);

    int fit = molecule_debye_fit(mol, data, &status);
    REQUIRE(status == 0); // control

    for (int not_data : {mol, pdb, fit}) {
        molecule_debye_fit(mol, not_data, &status);
        CHECK(status != 0);
    }
    for (int not_molecule : {data, pdb, fit}) {
        molecule_debye_fit(not_molecule, data, &status);
        CHECK(status != 0);
        iterative_fit_init(not_molecule, &status);
        CHECK(status != 0);
        double* I = nullptr;
        int n = 0;
        molecule_debye_exact(not_molecule, &I, &n, &status);
        CHECK(status != 0);
    }
    molecule_from_pdb_id(mol, &status);
    CHECK(status != 0);
}

TEST_CASE("object ids: a missing id and a wrong type give different errors") {
    auto last_error = [] {
        char* msg = nullptr;
        int status = 0;
        get_last_error_msg(&msg, &status);
        return std::string(msg);
    };

    int status = 0;
    int data = data_read("tests/files/2epe.dat", &status);
    REQUIRE(status == 0);
    int mol = molecule_from_file("tests/files/2epe.pdb", &status);
    REQUIRE(status == 0);

    molecule_debye_fit(mol, mol, &status);
    REQUIRE(status != 0);
    CHECK(last_error() == "Object \"" + std::to_string(mol) + "\" has the wrong type (expected: dataset).");

    deallocate(data, &status);
    REQUIRE(status == 0);
    molecule_debye_fit(mol, data, &status);
    REQUIRE(status != 0);
    CHECK(last_error() == "No object with id \"" + std::to_string(data) + "\" exists (expected: dataset). It may have been deallocated.");
}

// the Gaussian form factor of one lattice cell of volume V = spacing^3, as in the Grid excluded volume model
static double cell_ff(double q, double spacing) {
    double V = std::pow(spacing, 3);
    return V*std::exp(-std::pow(V, 2./3)*q*q/(4*std::numbers::pi));
}

TEST_CASE("shape_debye_userq: two cells") {
    // one pair distance, so the weighted bin centre is the distance itself and the result is exact
    // the lattice may have any origin, so the cells are also shifted off the lattice through the origin
    for (double spacing : {1.0, 0.5}) {
        for (double offset : {0.0, 0.5, 0.3, 1e4 + 0.25}) {
            double o = offset*spacing;
            std::vector<double> x = {o, 3*spacing + o}, y = {spacing - o, spacing - o}, z = {-2*spacing + o, 2*spacing + o};
            double d = 5*spacing;
            std::vector<double> q = {0, 0.1, 0.3, 0.7}, I(q.size());
            int status = 1;
            shape_debye_userq(x.data(), y.data(), z.data(), 2, spacing, q.data(), I.data(), static_cast<int>(q.size()), &status);
            REQUIRE(status == 0);
            for (unsigned int i = 0; i < q.size(); ++i) {
                double sinc = q[i] == 0 ? 1 : std::sin(q[i]*d)/(q[i]*d);
                CHECK_THAT(I[i], Catch::Matchers::WithinRel((2 + 2*sinc)*std::pow(cell_ff(q[i], spacing), 2), 1e-5));
            }
        }
    }
}

TEST_CASE("shape_debye_userq: homogeneous sphere") {
    // the grid models a homogeneous sphere, so it must reproduce the analytical intensity of a sphere of the same volume up
    // to the boundary effects of the lattice representation (~4% of the local curve height by q = 0.5); measured against
    // the local curve height, since the relative error is meaningless at its zeros
    ausaxs::settings::axes::bin_width = 0.05; // the default bins are the dominant error for a body this smooth
    double R = 20, spacing = 1;
    std::vector<double> x, y, z;
    for (int i = -21; i <= 21; ++i) {
        for (int j = -21; j <= 21; ++j) {
            for (int k = -21; k <= 21; ++k) {
                if (R*R < i*i + j*j + k*k) {continue;}
                x.push_back(i + 7); y.push_back(j - 3); z.push_back(k); // an arbitrary offset
            }
        }
    }
    int n = static_cast<int>(x.size());
    double R_eff = std::cbrt(3.*n/(4*std::numbers::pi));

    std::vector<double> q, I;
    for (double qi = 1e-3; qi <= 0.5; qi += 0.005) {q.push_back(qi);}
    I.resize(q.size());
    int status = 1;
    shape_debye_userq(x.data(), y.data(), z.data(), n, spacing, q.data(), I.data(), static_cast<int>(q.size()), &status);
    REQUIRE(status == 0);
    CHECK_THAT(I[0], Catch::Matchers::WithinRel(std::pow(n*cell_ff(q[0], spacing), 2), 1e-3));

    std::vector<double> exact(q.size());
    for (unsigned int i = 0; i < q.size(); ++i) {
        double s = q[i]*R_eff, V = n*std::pow(spacing, 3);
        exact[i] = std::pow(V*3*(std::sin(s) - s*std::cos(s))/(s*s*s), 2);
    }
    double height = 0;
    for (int i = static_cast<int>(q.size())-1; 0 <= i; --i) {
        height = std::max(height, exact[i]);
        CHECK(std::abs(I[i] - exact[i]) < 5e-2*height);
    }
}

TEST_CASE("shape_debye_userq: invalid input") {
    std::vector<double> q = {0.1}, I(1);
    int status = 0;
    std::vector<double> x = {0, 0}, y = {0, 0}, z = {0, 1.5};
    shape_debye_userq(x.data(), y.data(), z.data(), 2, 1, q.data(), I.data(), 1, &status);
    CHECK(status != 0); // off the lattice

    status = 0;
    z = {1, 1};
    shape_debye_userq(x.data(), y.data(), z.data(), 2, 1, q.data(), I.data(), 1, &status);
    CHECK(status != 0); // the same site twice

    status = 0;
    shape_debye_userq(x.data(), y.data(), z.data(), 0, 1, q.data(), I.data(), 1, &status);
    CHECK(status != 0); // empty
}
