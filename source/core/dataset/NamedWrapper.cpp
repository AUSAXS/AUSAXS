// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#include <dataset/NamedWrapper.h>

#include <dataset/Dataset.h>
#include <dataset/Dataset2D.h>
#include <dataset/SimpleDataset.h>
#include <io/File.h>
#include <io/detail/dataset/QUnitAnnotation.h>

#include <algorithm>
#include <cassert>
#include <iomanip>
#include <sstream>
#include <string>
#include <utility>

using namespace ausaxs;

template<typename T>
void NamedWrapper<T>::set_default_names() {
    names.resize(this->size_cols());
    for (int i = 0; i < this->size_cols(); i++) {
        names[i] = "col_" + std::to_string(i);
    }
}

template<typename T>
void NamedWrapper<T>::set_col_names(const std::vector<std::string>& new_names) {
    assert(static_cast<int>(new_names.size()) == this->size_cols() && "NamedWrapper::set_col_names: Number of names does not match number of columns.");
    names = new_names;
}

template<typename T>
void NamedWrapper<T>::set_col_names(int i, const std::string& name) {
    names[i] = name;
}

template<typename T>
std::vector<std::string> NamedWrapper<T>::get_col_names() const {
    return names;
}

template<typename T>
std::string NamedWrapper<T>::get_col_names(int i) const {
    return names[i];
}

template<typename T>
bool NamedWrapper<T>::is_named() const noexcept {
    for (int i = 0; i < this->size_cols(); i++) {
        if (names[i] != "col_" + std::to_string(i)) {
            return true;
        }
    }
    return false;
}

template<typename T>
MutableColumn<double> NamedWrapper<T>::col(std::string_view column) {
    for (int i = 0; i < static_cast<int>(names.size()); ++i) {
        if (names[i] == column) {
            return this->col(i);
        }
    }
    assert(false && "NamedWrapper::col: Column not found.");
    std::unreachable();
}

template<typename T>
ConstColumn<double> NamedWrapper<T>::col(std::string_view column) const {
    for (int i = 0; i < static_cast<int>(names.size()); ++i) {
        if (names[i] == column) {
            return this->col(i);
        }
    }
    assert(false && "NamedWrapper::col: Column not found.");
    std::unreachable();
}

template<typename T>
NamedWrapper<Dataset> NamedWrapper<T>::select_columns(std::initializer_list<std::string_view> cols) const {
    std::vector<int> indices(cols.size());
    std::transform(cols.begin(), cols.end(), indices.begin(), [this](std::string_view name) {
        for (int i = 0; i < static_cast<int>(names.size()); i++) {
            if (names[i] == name) {return i;}
        }
        assert(false && "NamedWrapper::select_columns: Column not found.");
        std::unreachable();
    });
    
    NamedWrapper<Dataset> new_dataset = this->select_columns(indices);
    std::vector<std::string> col_names(cols.size());
    for (int i = 0; i < static_cast<int>(cols.size()); i++) {
        col_names[i] = names[indices[i]];
    }
    new_dataset.names = std::move(col_names);
    return new_dataset;
}

template<typename T>
void NamedWrapper<T>::save(const io::File& path, const std::string& header) const {
    assert(this->size_cols() <= static_cast<int>(names.size()) && "NamedWrapper::save: Number of column names does not match number of columns.");

    std::stringstream output;

    // annotate with the unit our q-values are in, so a re-read cannot rescale them
    output << io::detail::dataset::qunit::unit_line(header);

    // write header
    if (!header.empty()) {
        output << header << "\n";
    }

    // write column titles
    for (int j = 0; j < this->size_cols(); j++) {
        output << std::left << std::setw(16) << names[j] << "\t";
    }
    output << "\n";

    // write data
    for (int i = 0; i < this->size_rows(); i++) {
        for (int j = 0; j < this->size_cols()-1; j++) {
            output << std::left << std::setw(16) << std::setprecision(8) << std::scientific << this->index(i, j) << "\t";
        }
        output << this->index(i, this->size_cols()-1) << "\n";
    }
    path.create(output.str());
}

template struct ausaxs::NamedWrapper<Dataset>;
template struct ausaxs::NamedWrapper<Dataset2D>;
template struct ausaxs::NamedWrapper<SimpleDataset>;