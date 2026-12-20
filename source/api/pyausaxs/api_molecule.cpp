// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#include <api/pyausaxs/api_molecule.h>

#include <api/ObjectStorage.h>
#include <data/Body.h>
#include <data/Molecule.h>
#include <data/state/Signaller.h>  // IWYU pragma: keep
#include <fitter/SmartFitter.h>
#include <hist/distribution/Distribution1D.h>
#include <hist/scattering_model/DebyeGradient.h>
#include <hist/scattering_model/ExactDebyeCalculator.h>
#include <hist/scattering_model/IScatteringModel.h>
#include <hist/scattering_model/ScatteringModelPoint.h>
#include <hist/scattering_model/amplitude/ScatteringAmplitude.h>
#include <io/pdb/PDBStructure.h>
#include <math/Vector3.h>
#include <settings/All.h>
#include <utility/Exceptions.h>

#include <algorithm>
#include <cassert>
#include <optional>
#include <string>
#include <utility>

using namespace ausaxs;
using namespace ausaxs::data;

int molecule_from_file(const char* filename, int* status) {return execute_with_catch([&]() {
    auto molecule = data::Molecule(std::string(filename));
    auto molecule_id = api::ObjectStorage::register_object(std::move(molecule));
    return molecule_id;
}, status);}

int molecule_from_pdb_id(int pdb_id, int* status) {return execute_with_catch([&]() {
    auto& pdb = api::ObjectStorage::get<io::pdb::PDBStructure>(pdb_id, "pdb");
    auto molecule = Molecule({Body(pdb)});
    auto molecule_id = api::ObjectStorage::register_object(std::move(molecule));
    return molecule_id;
}, status);}

int molecule_from_arrays(double* xx, double* yy, double* zz, double* ww, int n_atoms, int* status) {return execute_with_catch([&]() {
    std::vector<data::Atom> atoms(n_atoms);
    std::vector<double> x(xx, xx + n_atoms);
    std::vector<double> y(yy, yy + n_atoms);
    std::vector<double> z(zz, zz + n_atoms);
    std::vector<double> w(ww, ww + n_atoms);
    for (int i = 0; i < n_atoms; ++i) {
        atoms[i] = data::Atom({x[i], y[i], z[i]}, w[i]);
    }
    auto molecule = Molecule({Body{atoms}});
    auto molecule_id = api::ObjectStorage::register_object(std::move(molecule));
    return molecule_id;
}, status);}

namespace {
struct _molecule_get_data_obj {
    _molecule_get_data_obj(int n_atoms, int n_waters) :
        ax(n_atoms), ay(n_atoms), az(n_atoms), aw(n_atoms),
        wx(n_waters), wy(n_waters), wz(n_waters), ww(n_waters), 
        aform_factors(n_atoms), aform_factors_ptr(n_atoms)
    {}
    std::vector<double> ax, ay, az, aw, wx, wy, wz, ww;
    std::vector<std::string> aform_factors;
    std::vector<const char*> aform_factors_ptr;
};
}
int molecule_get_data(
    int molecule_id,
    double** ax_out, double** ay_out, double** az_out, double** aw_out, const char*** aform_factors_out,
    double** wx_out, double** wy_out, double** wz_out, double** ww_out,
    int* na, int* nw, int* status
) {return execute_with_catch([&]() {
    auto& molecule = api::ObjectStorage::get<Molecule>(molecule_id, "molecule");
    auto atoms = molecule.get_atoms();
    auto waters = molecule.get_waters();
    _molecule_get_data_obj data(static_cast<int>(atoms.size()), static_cast<int>(waters.size()));
    for (int i = 0; i < static_cast<int>(atoms.size()); ++i) {
        const auto& atom = atoms[i];
        data.ax[i] = atom.coordinates().x();
        data.ay[i] = atom.coordinates().y();
        data.az[i] = atom.coordinates().z();
        data.aw[i] = atom.weight();
        data.aform_factors[i] = form_factor::to_string(atom.form_factor_type());
        data.aform_factors_ptr[i] = data.aform_factors[i].c_str();
    }
    for (int i = 0; i < static_cast<int>(waters.size()); ++i) {
        const auto& water = waters[i];
        data.wx[i] = water.coords.x();
        data.wy[i] = water.coords.y();
        data.wz[i] = water.coords.z();
        data.ww[i] = water.weight();
    }
    int data_id = api::ObjectStorage::register_object(std::move(data));
    auto* ref = api::ObjectStorage::get_object<_molecule_get_data_obj>(data_id);
    *ax_out = ref->ax.data();
    *ay_out = ref->ay.data();
    *az_out = ref->az.data();
    *aw_out = ref->aw.data();
    *wx_out = ref->wx.data();
    *wy_out = ref->wy.data();
    *wz_out = ref->wz.data();
    *ww_out = ref->ww.data();
    *aform_factors_out = ref->aform_factors_ptr.data();
    *na = static_cast<int>(atoms.size());
    *nw = static_cast<int>(waters.size());
    return data_id;
}, status);}

void molecule_hydrate(
    int molecule_id,
    int* status
) {execute_with_catch([&]() {
    auto& molecule = api::ObjectStorage::get<Molecule>(molecule_id, "molecule");
    molecule.generate_new_hydration();
}, status);}

namespace {
struct _molecule_distance_histogram_obj {
    explicit _molecule_distance_histogram_obj(int n_bins) : aa(n_bins), aw(n_bins), ww(n_bins), axis(n_bins) {}
    std::vector<double> aa, aw, ww, axis;
};
}
int molecule_distance_histogram(
    int molecule_id,
    double** aa, double** aw, double** ww, double** axis, int* n_bins, 
    int* status
) {return execute_with_catch([&]() {
    auto& molecule = api::ObjectStorage::get<Molecule>(molecule_id, "molecule");
    molecule.reset_histogram_manager();
    auto hist = molecule.get_histogram();
    auto& aa_dist = hist->get_aa_counts();
    auto& aw_dist = hist->get_aw_counts();
    auto& ww_dist = hist->get_ww_counts();
    const auto& d_axis = hist->get_d_axis();
    assert(
        (static_cast<int>(d_axis.size()) == aa_dist.size() && static_cast<int>(d_axis.size()) == aw_dist.size() && static_cast<int>(d_axis.size()) == ww_dist.size()) 
        && "Misaligned distance vectors."
    );

    _molecule_distance_histogram_obj data(aa_dist.size());
    std::ranges::copy(aa_dist.get_content(), data.aa.begin());
    std::ranges::copy(aw_dist.get_content(), data.aw.begin());
    std::ranges::copy(ww_dist.get_content(), data.ww.begin());
    std::ranges::copy(d_axis, data.axis.begin());

    int data_id = api::ObjectStorage::register_object(std::move(data));
    auto* ref = api::ObjectStorage::get_object<_molecule_distance_histogram_obj>(data_id);
    *aa = ref->aa.data();
    *aw = ref->aw.data();
    *ww = ref->ww.data();
    *axis = ref->axis.data();
    *n_bins = static_cast<int>(d_axis.size());
    return data_id;
}, status);}

namespace {
// Selects the settings of a raw calculation for one scope and then restores the ones it found, also on a throw, so a raw
// calculation never changes the result of a later non-raw one.
struct RawScope {
    settings::exv::ExvMethod old_exv = settings::exv::exv_method;
    settings::hist::WeightedBins old_weighted_bins = settings::hist::weighted_bins;
    RawScope() {
        settings::exv::exv_method = settings::exv::ExvMethod::None; // point scatterers with their weights, without any excluded volume
        settings::hist::weighted_bins = true;                       // raw profiles must hold at any q, far beyond the range auto judges unweighted bins by
    }
    ~RawScope() {
        settings::exv::exv_method = old_exv;
        settings::hist::weighted_bins = old_weighted_bins;
    }
};

struct _molecule_distance_histogram_raw_obj {
    explicit _molecule_distance_histogram_raw_obj(int n_bins) : counts(n_bins), axis(n_bins) {}
    std::vector<double> counts, axis;
};
}
int molecule_distance_histogram_raw(
    int molecule_id,
    double** counts, double** axis, int* n_bins,
    int* status
) {return execute_with_catch([&]() {
    RawScope raw;

    auto& molecule = api::ObjectStorage::get<Molecule>(molecule_id, "molecule");
    molecule.reset_histogram_manager(); // rebuilt with the raw settings
    auto hist = molecule.get_total_histogram();
    const auto& p_tot = hist->get_weighted_counts();
    const auto& d_axis = hist->get_d_axis();
    assert(p_tot.size() == d_axis.size() && "Misaligned distance vectors.");

    _molecule_distance_histogram_raw_obj data(static_cast<int>(d_axis.size()));
    std::ranges::copy(p_tot, data.counts.begin());
    std::ranges::copy(d_axis, data.axis.begin());

    int data_id = api::ObjectStorage::register_object(std::move(data));
    auto* ref = api::ObjectStorage::get_object<_molecule_distance_histogram_raw_obj>(data_id);
    *counts = ref->counts.data();
    *axis = ref->axis.data();
    *n_bins = static_cast<int>(d_axis.size());
    return data_id;
}, status);}

namespace {

struct _molecule_debye_obj {
    std::vector<double> I;
};

// Store a profile on the set q axis, and point the outputs at it.
int register_profile(std::vector<double> I, double** I_out, int* n_points) {
    int data_id = api::ObjectStorage::register_object(_molecule_debye_obj{.I = std::move(I)});
    auto* ref = api::ObjectStorage::get_object<_molecule_debye_obj>(data_id);
    *I_out = ref->I.data();
    *n_points = static_cast<int>(ref->I.size());
    return data_id;
}

std::vector<double> settings_q_axis() {
    return constants::axes::q_axis.sub_axis_covering(settings::axes::qmin, settings::axes::qmax).as_vector();
}
}
int molecule_debye(
    int molecule_id, 
    double** I, int* n_points,
    int* status
) {return execute_with_catch([&]() {
    auto& molecule = api::ObjectStorage::get<Molecule>(molecule_id, "molecule");
    molecule.reset_histogram_manager();
    return register_profile(molecule.get_histogram()->debye_transform().get_intensity(), I, n_points);
}, status);}

void molecule_debye_userq(
    int molecule_id, 
    double* q, double* I, int n_points,
    int* status
) {execute_with_catch([&]() {
    if (n_points <= 0) {throw except::invalid_argument("molecule_debye_userq: at least one q value is required.");}
    auto& molecule = api::ObjectStorage::get<Molecule>(molecule_id, "molecule");
    molecule.reset_histogram_manager();
    std::vector<double> q_vals(q, q + n_points);
    auto hist = molecule.get_histogram();
    auto debye_I = hist->debye_transform(q_vals);
    assert(debye_I.size() == n_points && "Debye transform returned an unexpected number of points.");
    for (int i = 0; i < n_points; ++i) {
        I[i] = debye_I.y(i);
    }
}, status);}

namespace {
    using Centre = std::optional<Vector3<double>>; // nullopt: the centroid of the excess scattering length

    struct _molecule_debye_amplitude_obj {
        std::vector<double> I, A;
    };

    int amplitude(int molecule_id, const Centre& centre, double** A, int* n_points) {
        auto& molecule = api::ObjectStorage::get<Molecule>(molecule_id, "molecule");
        molecule.reset_histogram_manager(); // as molecule_debye, so a changed configuration takes effect
        return register_profile(molecule.get_scattering_amplitude()->evaluate(settings_q_axis(), centre), A, n_points);
    }

    void amplitude_userq(int molecule_id, const Centre& centre, const double* q, double* A, int n_points) {
        if (n_points <= 0) {throw except::invalid_argument("molecule_amplitude_userq: at least one q value is required.");}
        auto& molecule = api::ObjectStorage::get<Molecule>(molecule_id, "molecule");
        molecule.reset_histogram_manager();
        std::ranges::copy(molecule.get_scattering_amplitude()->evaluate(std::vector<double>(q, q + n_points), centre), A);
    }

    int debye_amplitude(int molecule_id, const Centre& centre, double** I, double** A, int* n_points) {
        auto& molecule = api::ObjectStorage::get<Molecule>(molecule_id, "molecule");
        molecule.reset_histogram_manager();
        auto model = molecule.get_histogram();
        auto debye_I = model->debye_transform();
        _molecule_debye_amplitude_obj data;
        data.I = debye_I.get_intensity();
        data.A = molecule.get_scattering_amplitude()->evaluate(debye_I.get_axis().as_vector(), centre, model->get_parameters());
        int data_id = api::ObjectStorage::register_object(std::move(data));
        auto* ref = api::ObjectStorage::get_object<_molecule_debye_amplitude_obj>(data_id);
        *I = ref->I.data();
        *A = ref->A.data();
        *n_points = static_cast<int>(ref->I.size());
        return data_id;
    }

    Vector3<double> to_centre(const double* centre) {return {centre[0], centre[1], centre[2]};}
}

int molecule_amplitude(int molecule_id, const double* centre, double** A, int* n_points, int* status) {
    return execute_with_catch([&]() {return amplitude(molecule_id, to_centre(centre), A, n_points);}, status);
}

int molecule_amplitude_centroid(int molecule_id, double** A, int* n_points, int* status) {
    return execute_with_catch([&]() {return amplitude(molecule_id, std::nullopt, A, n_points);}, status);
}

void molecule_amplitude_userq(int molecule_id, const double* centre, double* q, double* A, int n_points, int* status) {
    execute_with_catch([&]() {amplitude_userq(molecule_id, to_centre(centre), q, A, n_points);}, status);
}

void molecule_amplitude_centroid_userq(int molecule_id, double* q, double* A, int n_points, int* status) {
    execute_with_catch([&]() {amplitude_userq(molecule_id, std::nullopt, q, A, n_points);}, status);
}

int molecule_beta(int molecule_id, const double* centre, double** I, double** A, int* n_points, int* status) {
    return execute_with_catch([&]() {return debye_amplitude(molecule_id, to_centre(centre), I, A, n_points);}, status);
}

int molecule_beta_centroid(int molecule_id, double** I, double** A, int* n_points, int* status) {
    return execute_with_catch([&]() {return debye_amplitude(molecule_id, std::nullopt, I, A, n_points);}, status);
}

namespace {
hist::ScatteringModelPoint raw_histogram(int molecule_id) {
    RawScope raw;
    auto& molecule = api::ObjectStorage::get<Molecule>(molecule_id, "molecule");
    molecule.reset_histogram_manager(); // rebuilt with the raw settings
    return hist::ScatteringModelPoint(std::move(*molecule.get_total_histogram()));
}
}

int molecule_debye_raw(
    int molecule_id,
    double** I, int* n_points,
    int* status
) {return execute_with_catch([&]() {
    return register_profile(raw_histogram(molecule_id).debye_transform().get_intensity(), I, n_points);
}, status);}

void molecule_debye_raw_userq(
    int molecule_id, 
    double* q, double* I, int n_points,
    int* status
) {execute_with_catch([&]() {
    if (n_points <= 0) {throw except::invalid_argument("molecule_debye_raw_userq: at least one q value is required.");}
    std::vector<double> q_vals(q, q + n_points);
    auto debye_I = raw_histogram(molecule_id).debye_transform(q_vals);
    assert(debye_I.size() == n_points && "Raw Debye transform returned an unexpected number of points.");
    for (int i = 0; i < n_points; ++i) {
        I[i] = debye_I.y(i);
    }
}, status);}

int molecule_debye_exact(
    int molecule_id,
    double** I, int* n_points,
    int* status
) {return execute_with_catch([&]() {
    auto& molecule = api::ObjectStorage::get<Molecule>(molecule_id, "molecule");
    auto qv = settings_q_axis();
    auto Iq = hist::exact_debye_transform(molecule, qv);
    // remove form factor added by exact_debye
    std::ranges::transform(Iq, qv, Iq.begin(), [] (double I, double q) {return I*std::exp(q*q);});
    return register_profile(std::move(Iq), I, n_points);
}, status);}

void molecule_debye_exact_userq(
    int molecule_id, 
    double* q, double* I, int n_points,
    int* status
) {execute_with_catch([&]() {
    if (n_points <= 0) {throw except::invalid_argument("molecule_debye_exact_userq: at least one q value is required.");}
    auto& molecule = api::ObjectStorage::get<Molecule>(molecule_id, "molecule");
    std::vector<double> q_vals(q, q + n_points);
    auto Iq = hist::exact_debye_transform(molecule, q_vals);
    assert(static_cast<int>(Iq.size()) == n_points && "Exact Debye transform returned an unexpected number of points.");
    for (int i = 0; i < n_points; ++i) {
        I[i] = Iq[i]*std::exp(q_vals[i]*q_vals[i]); // remove form factor added by exact_debye
    }
}, status);}

void molecule_set_coordinates(
    int molecule_id,
    const double* x, const double* y, const double* z, int n_atoms,
    int* status
) {execute_with_catch([&]() {
    auto& molecule = api::ObjectStorage::get<Molecule>(molecule_id, "molecule");
    if (n_atoms != molecule.size_atom()) {
        throw except::size_error("molecule_set_coordinates: expected " + std::to_string(molecule.size_atom()) + " atoms, got " + std::to_string(n_atoms) + ".");
    }
    int i = 0;
    for (auto& atom : molecule.iterate_atoms()) {
        atom.coordinates() = {x[i], y[i], z[i]};
        ++i;
    }
    for (const auto& body : molecule.get_bodies()) {body.get_signaller()->modified_internal();}
    molecule.clear_grid();
}, status);}

void molecule_debye_raw_vjp(
    int molecule_id,
    const double* q, const double* v, int n_points,
    double* gx, double* gy, double* gz, int n_atoms,
    int* status
) {execute_with_catch([&]() {
    if (n_points <= 0) {throw except::invalid_argument("molecule_debye_raw_vjp: at least one q value is required.");}
    auto& molecule = api::ObjectStorage::get<Molecule>(molecule_id, "molecule");
    if (n_atoms != molecule.size_atom()) {
        throw except::size_error("molecule_debye_raw_vjp: expected " + std::to_string(molecule.size_atom()) + " atoms, got " + std::to_string(n_atoms) + ".");
    }
    auto gradient = hist::debye_raw_vjp(molecule, std::vector<double>(q, q + n_points), std::vector<double>(v, v + n_points));
    for (int i = 0; i < n_atoms; ++i) {
        gx[i] = gradient[i].x();
        gy[i] = gradient[i].y();
        gz[i] = gradient[i].z();
    }
}, status);}

int molecule_debye_fit(
    int molecule_id, int data_id,
    int* status
) {return execute_with_catch([&]() {
    auto& molecule = api::ObjectStorage::get<Molecule>(molecule_id, "molecule");
    molecule.reset_histogram_manager();
    auto& dataset = api::ObjectStorage::get<SimpleDataset>(data_id, "dataset");
    auto fitter = fitter::SmartFitter(dataset, molecule.get_histogram());
    int fit_result_id = api::ObjectStorage::register_object(fitter.fit());
    return fit_result_id;
}, status);}

void molecule_clear_hydration(
    int molecule_id,
    int* status
) {execute_with_catch([&]() {
    auto& molecule = api::ObjectStorage::get<Molecule>(molecule_id, "molecule");
    molecule.clear_hydration();
}, status);}

void molecule_Rg(
    int molecule_id,
    double* Rg,
    int* status
) {execute_with_catch([&]() {
    auto& molecule = api::ObjectStorage::get<Molecule>(molecule_id, "molecule");
    *Rg = molecule.get_Rg();
}, status);}