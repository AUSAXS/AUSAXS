// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#include <io/detail/dataset/XVGReader.h>

#include <dataset/Dataset.h>
#include <math/Statistics.h>
#include <settings/GeneralSettings.h>
#include <settings/HistogramSettings.h>
#include <utility/Console.h>
#include <utility/StringUtils.h>

#include <fstream>
#include <string>
#include <vector>

using namespace ausaxs;

namespace {
    std::unique_ptr<Dataset> parse_data(
        const std::vector<std::string>& header, const std::vector<int>& col_number, std::vector<std::vector<double>>& row_data, 
        const io::ExistingFile& path, int expected_cols
    ) {
        if (row_data.empty()) {throw except::io_error("XVGReader::parse_data: No data could be read from the file.");}
        int mode = stats::mode(col_number);

        // sanity check: comparing the detected number of columns with the header
        if (!header.empty() && header.back().find("type") != std::string::npos) {
            std::string type = header.back().substr(6);
            if (mode == 2) {
                if (type != "xy") {console::print_warning("The column format of the file \"" + path.str() + "\" may be incompatible. Ensure it is of the form [q | I].");}
            }
            else if (mode == 3) {
                if (type != "xydy") {console::print_warning("The column format of the file \"" + path.str() + "\" may be incompatible. Ensure it is of the form [q | I | Ierr].");}
            }
            else if (mode == 4) {
                if (type != "xydxdy") {console::print_warning("The column format of the file \"" + path.str() + "\" may be incompatible. Ensure it is of the form [q | I | Ierr | qerr].");}
            }
        }

        // check that we have at least the expected number of columns
        if (expected_cols != 0 && mode < expected_cols) {
            throw except::io_error("XVGReader::parse_data: " + io::detail::dataset::message_too_few_columns(path, mode, expected_cols));
        }

        // copy the data to the dataset
        std::unique_ptr<Dataset> dataset;
        int count = 0;
        {
            // first copy all rows with the most common number of columns to a temporary vector
            std::vector<std::vector<double>> data_cols;
            for (auto& row : row_data) {
                if (static_cast<int>(row.size()) != mode) {continue;}     // skip rows with the wrong number of columns
                if (count++ < settings::axes::skip) {continue;}  // skip the first few rows if requested
                data_cols.emplace_back(std::move(row));
            }

            // having too many columns is not a problem, but we should inform the user and then ignore the extra columns
            if (expected_cols != 0 && mode != expected_cols) {
                // shorten the data to the expected number of columns
                for (auto& col : data_cols) {
                    std::vector<double> row(expected_cols);
                    for (int j = 0; j < expected_cols; j++) {
                        row[j] = col[j];
                    }
                    col = std::move(row);
                }
                mode = expected_cols;
            }

            // add the data to the dataset
            // dataset = std::make_shared<Dataset>(std::move(data_cols));
            dataset = std::make_unique<Dataset>(0, mode);
            for (const auto& data_col : data_cols) {
                dataset->push_back(data_col);
            }
        }

        // skip the first few rows if requested
        if (settings::axes::skip != 0) {
            console::print_text("Skipped " + std::to_string(count - dataset->size_rows()) + " data points from beginning of file.");
        }

        // verify that at least one row was read correctly
        if (dataset->empty()) {
            throw except::io_error("XVGReader::parse_data: No data could be read from the file.");
        }

        // unit conversion: .xvg files are written in [nm] unless the user says otherwise
        settings::general::QUnit unit = settings::general::input_q_unit;
        if (!settings::general::helper::is_user_defined(unit) || settings::general::helper::is_nanometers(unit)) {
            console::print_text("Assuming q is given in units of [nm].");
            for (int i = 0; i < dataset->size_rows(); i++) {
                dataset->index(i, 0) /= 10;
            }
        }
        
        // remove all rows outside the specified q-range
        if (settings::axes::clamp_to_qrange) {
            int N = dataset->size_rows();
            dataset->limit(0, settings::axes::qmin, settings::axes::qmax);
            if (N != dataset->size_rows()) {
                console::print_text(
                    "Removed " + std::to_string(N - dataset->size_rows()) + " data points outside specified q-range "
                    "[" + std::to_string(settings::axes::qmin) + ", " + std::to_string(settings::axes::qmax) + "]."
                );
            }
        }

        return dataset;
    };
}

std::unique_ptr<Dataset> io::detail::dataset::XVGReader::construct(const io::ExistingFile& path, int expected_cols) {
    console::print_info("\nReading dataset from \"" + path.str() + "\"");
    console::increment_indent guard;

    // check if file was succesfully opened
    std::ifstream input(path);
    if (!input.is_open()) {throw ausaxs::except::io_error("XVGReader::parse_data: Could not open file \"" + path.str() + "\"");}

    std::string line;
    std::vector<std::string> header;
    std::vector<std::vector<double>> row_data;
    std::vector<int> col_number;
    while(getline(input, line)) {
        if (line.empty()) {continue;}                           // skip empty lines
        if (line[0] == '#') {continue;}                         // skip comments
        if (line[0] == '@') {header.push_back(line); continue;} // save header lines

        // remove leading whitespace
        std::vector<std::string> tokens = utility::split(line, " ,\t\n\r"); // spaces, commas, and tabs can be used as separators

        // remove empty tokens
        {
            std::vector<std::string> new_tokens;
            for (const auto& token : tokens) {
                if (token.empty()) {
                    continue;
                }
                new_tokens.emplace_back(token);
            }
            tokens = std::move(new_tokens);
        }

        // check if all tokens are numbers
        bool skip = false;
        for (const auto& token : tokens) {
            if (token.find_first_not_of("0123456789+-.Ee\n\r") != std::string::npos) {
                skip = true;
            }
        }
        if (skip) {continue;}

        // add values to dataset
        std::vector<double> vals(tokens.size());
        for (int i = 0; i < static_cast<int>(tokens.size()); i++) {
            vals[i] = std::stod(tokens[i]);
        }
        row_data.push_back(vals);
        col_number.push_back(static_cast<int>(vals.size()));
    }

    auto dataset = parse_data(header, col_number, row_data, path, expected_cols);
    // check if the file is abnormally large
    if (dataset->size_rows() > 300) {
        // reread first line
        input.clear();
        input.seekg(0, std::ifstream::beg);
        getline(input, line);

        // check if file has already been rebinned
        if (!settings::axes::rebin) {
            // if not, suggest it to the user
            console::print_text_minor("File contains more than 300 rows. Consider rebinning the data.");
        }
    }

    console::print_text("Successfully read " + std::to_string(dataset->size_rows()) + " data points");
    return dataset;
}

std::vector<std::unique_ptr<Dataset>> io::detail::dataset::XVGReader::construct_multifile(const io::ExistingFile& path) {
    console::print_info("Reading dataset from \"" + path.str() + "\"");
    console::increment_indent guard;

    // disable text from parsing of each dataset section
    bool verbose = settings::general::verbose;
    settings::general::verbose = false;

    // check if file was succesfully opened
    std::ifstream input(path);
    if (!input.is_open()) {throw ausaxs::except::io_error("XVGReader::construct_multifile: Could not open file \"" + path.str() + "\"");}

    std::string line;
    std::vector<std::string> header;
    std::vector<std::vector<double>> row_data;
    std::vector<int> col_number;
    std::vector<std::unique_ptr<Dataset>> datasets;
    while(getline(input, line)) {
        if (line.find("@type") == std::string::npos) {continue;}
        header.emplace_back(line);

        while (getline(input, line) && line[0] != '&') {
            // remove leading whitespace
            std::vector<std::string> tokens = utility::split(line, " ,\t\n\r"); // spaces, commas, and tabs can be used as separators

            // remove empty tokens
            {
                std::vector<std::string> new_tokens;
                for (const auto& token : tokens) {
                    if (token.empty()) {
                        continue;
                    }
                    new_tokens.push_back(token);
                }
                tokens = std::move(new_tokens);
            }

            // check if all tokens are numbers
            bool skip = false;
            for (const auto& token : tokens) {
                if (token.find_first_not_of("0123456789+-.Ee\n\r") != std::string::npos) {
                    skip = true;
                }
            }
            if (skip) {continue;}

            // add values to dataset
            std::vector<double> vals(tokens.size());
            for (int i = 0; i < static_cast<int>(tokens.size()); i++) {
                vals[i] = std::stod(tokens[i]);
            }
            row_data.push_back(vals);
            col_number.push_back(static_cast<int>(vals.size()));
        }

        datasets.push_back(parse_data(header, col_number, row_data, path, 0));
        header.clear();
        row_data.clear();
        col_number.clear();
    }

    settings::general::verbose = verbose;
    console::print_text("Successfully read " + std::to_string(datasets.size()) + " datasets.");
    return datasets;
}