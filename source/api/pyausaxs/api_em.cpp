// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#include <api/pyausaxs/api_em.h>

#include <api/ObjectStorage.h>
#include <data/Molecule.h>
#include <dataset/SimpleDataset.h>
#include <em/ImageStack.h>
#include <em/detail/EMFitResult.h>
#include <io/ExistingFile.h>
#include <mini/detail/Parameter.h>
#include <utility/Exceptions.h>
#include <utility/Limit.h>

#include <memory>
#include <string>
#include <vector>

using namespace ausaxs;

int em_map_read(const char* filename, int* status) {return execute_with_catch([&]() {
    return api::ObjectStorage::register_object(std::make_unique<em::ImageStack>(io::ExistingFile(filename)));
}, status);}

void em_map_mass(int map_id, double level, double* mass, int* status) {execute_with_catch([&]() {
    auto& map = api::ObjectStorage::get<em::ImageStack>(map_id, "EM map");
    *mass = map.get_mass(map.from_level(level));
}, status);}

void em_map_save_model(int map_id, double level, const char* path, int* status) {execute_with_catch([&]() {
    auto& map = api::ObjectStorage::get<em::ImageStack>(map_id, "EM map");
    map.get_protein(map.from_level(level))->save(std::string(path));
}, status);}

int em_map_fit(int map_id, int data_id, double level_min, double level_max, int* status) {return execute_with_catch([&]() {
    auto& map = api::ObjectStorage::get<em::ImageStack>(map_id, "EM map");
    auto& data = api::ObjectStorage::get<SimpleDataset>(data_id, "dataset");
    Limit cutoffs(map.from_level(level_min), map.from_level(level_max));
    mini::Parameter param("cutoff", cutoffs.center(), cutoffs);
    std::unique_ptr<fitter::FitResult> fit = map.fit(data, param);
    return api::ObjectStorage::register_object(std::move(fit));
}, status);}

namespace {
    const fitter::EMFitResult& get_em_fit(int fit_id) {
        const auto* fit = dynamic_cast<const fitter::EMFitResult*>(&api::ObjectStorage::get<fitter::FitResult>(fit_id, "fit result"));
        if (fit == nullptr) {throw except::invalid_argument("Fit result \"" + std::to_string(fit_id) + "\" is not the result of an EM fit.");}
        return *fit;
    }
}

void em_fit_get_info(int fit_id, double* level, double* mass, int* status) {execute_with_catch([&]() {
    const auto& fit = get_em_fit(fit_id);
    *level = fit.level;
    *mass = fit.mass;
}, status);}

namespace {
struct _em_fit_get_landscape_obj {
    std::vector<double> level, chi2r, mass;
};
}
int em_fit_get_landscape(
    int fit_id, const char* name,
    double** level, double** chi2r, double** mass, int* n_points,
    int* status
) {return execute_with_catch([&]() {
    const auto& info = get_em_fit(fit_id).em_info;
    std::string which(name);
    const Dataset* landscape = nullptr;
    if (which == "evaluated") {landscape = &info.evaluated;}
    else if (which == "smoothed") {landscape = &info.smoothed;}
    else if (which == "minima") {landscape = &info.minima;}
    else if (which == "near_minimum") {landscape = &info.near_minimum;}
    else {throw except::invalid_argument("Unknown EM landscape \"" + which + R"(". Choose one of "evaluated", "smoothed", "minima" or "near_minimum".)");}

    _em_fit_get_landscape_obj data;
    int n = landscape->size_rows();
    if (n != 0) {
        data.level = landscape->col(0);
        data.chi2r = landscape->col(1);
        data.mass = landscape->col(2);
    }
    int data_id = api::ObjectStorage::register_object(std::move(data));
    auto* ref = api::ObjectStorage::get_object<_em_fit_get_landscape_obj>(data_id);
    *level = ref->level.data();
    *chi2r = ref->chi2r.data();
    *mass = ref->mass.data();
    *n_points = n;
    return data_id;
}, status);}
