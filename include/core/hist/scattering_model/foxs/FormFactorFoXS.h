// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#pragma once

#include <form_factor/FormFactorType.h>
#include <form_factor/lookup/FormFactorManager.h>
#include <form_factor/lookup/FormFactorProduct.h>
#include <utility/Exceptions.h>

#include <cmath>
#include <vector>

namespace ausaxs::form_factor::foxs {
    class FormFactorFoXS {
        public:
            FormFactorFoXS(double q0) : q0(q0) {}

            double evaluate(double q) const {
                return q0*std::exp(-modulation*q*q);
            }

            /**
             * @brief Evaluate the self-correlation form factor at a given q value.
             *        The scatterer is spherically symmetric, so this is the squared amplitude.
             */
            double evaluate_self(double q) const {
                double f = evaluate(q);
                return f*f;
            }

        private:
            double q0 = 1;
            double modulation = 0.23/2;
    };

    namespace storage {
        namespace atomic {
            static FormFactorFoXS get_form_factor(form_factor_t type) {
                switch (type) {
                    case form_factor_t::WATER:              [[fallthrough]];
                    case form_factor_t::D:                  [[fallthrough]]; // the same electrons as hydrogen
                    case form_factor_t::H:                  return {0.999953};
                    case form_factor_t::C:                  return {5.9992};
                    case form_factor_t::N:                  return {6.9946};
                    case form_factor_t::O:                  return {7.9994};
                    case form_factor_t::S:                  return {15.9998};
                    case form_factor_t::CH:                 return {6.99915};
                    case form_factor_t::CH2:                return {7.99911};
                    case form_factor_t::CH3:                return {8.99906};
                    case form_factor_t::NH:                 return {7.99455};
                    case form_factor_t::NH2:                return {8.99451};
                    case form_factor_t::NH3:                return {9.99446};
                    case form_factor_t::OH:                 return {8.99935};
                    case form_factor_t::SH:                 return {16.9998};
                    case form_factor_t::OTHER:              return {17.99};
                    case form_factor_t::EXCLUDED_VOLUME:    return {0};
                    default:
                        throw ausaxs::except::runtime_error("form_factor::foxs::storage::get_form_factor: Invalid form factor type (enum " + std::to_string(static_cast<int>(type)) + ")");
                }
            }

            [[maybe_unused]] static lookup::table_t generate_table() {
                const auto* ff_tables = form_factor::manager::get_active_product_tables();
                auto ff_indices = ff_tables->ff_indices;
                lookup::table_t table(ff_tables->active_count, ff_tables->active_count);
                for (int i = form_factor::start_index_for_explicit_exv(); i < ff_tables->active_count; ++i) {
                    for (int j = form_factor::start_index_for_explicit_exv(); j < i; ++j) {
                        table.index(i, j) = FormFactorProduct(
                            get_form_factor(static_cast<form_factor_t>(ff_indices[i])), 
                            get_form_factor(static_cast<form_factor_t>(ff_indices[j]))
                        );
                        table.index(j, i) = table.index(i, j);
                    }
                    table.index(i, i) = FormFactorProduct(
                        get_form_factor(static_cast<form_factor_t>(ff_indices[i])), 
                        get_form_factor(static_cast<form_factor_t>(ff_indices[i]))
                    );
                }
                return table;
            }

            [[maybe_unused]] static std::vector<manager::detail::profile_t> generate_self_table() {
                const auto* ff_tables = form_factor::manager::get_active_product_tables();
                std::vector<manager::detail::profile_t> table(ff_tables->active_count);
                for (int i = form_factor::start_index_for_explicit_exv(); i < ff_tables->active_count; ++i) {
                    auto ff = get_form_factor(static_cast<form_factor_t>(ff_tables->ff_indices[i]));
                    for (int q = 0; q < static_cast<int>(constants::axes::q_axis.bins); ++q) {
                        table[i][q] = ff.evaluate_self(constants::axes::q_vals[q]);
                    }
                }
                return table;
            }
        }

        namespace exv {
            static FormFactorFoXS get_form_factor(form_factor_t type) {
                switch (type) {
                    case form_factor_t::WATER:  [[fallthrough]];
                    case form_factor_t::D:      [[fallthrough]]; // the same displaced volume as hydrogen
                    case form_factor_t::H:      return {1.7201};
                    case form_factor_t::C:      return {5.49096};
                    case form_factor_t::N:      return {0.83166};
                    case form_factor_t::O:      return {3.04942};
                    case form_factor_t::S:      return {6.63324};
                    case form_factor_t::CH:     return {7.21106};
                    case form_factor_t::CH2:    return {8.93116};
                    case form_factor_t::CH3:    return {10.6513};
                    case form_factor_t::NH:     return {2.55176};
                    case form_factor_t::NH2:    return {4.27186};
                    case form_factor_t::NH3:    return {5.99196};
                    case form_factor_t::OH:     return {4.76952};
                    case form_factor_t::SH:     return {8.35334};
                    case form_factor_t::OTHER:  return {1.399};
                    default:
                        throw ausaxs::except::runtime_error("form_factor::foxs::storage::exv::get_form_factor: Invalid form factor type (enum " + std::to_string(static_cast<int>(type)) + ")");
                }
            }

            [[maybe_unused]] static lookup::table_t generate_table() {
                const auto* ff_tables = form_factor::manager::get_active_product_tables();
                auto ff_indices = ff_tables->ff_indices;
                lookup::table_t table(ff_tables->active_count, ff_tables->active_count);
                for (int i = form_factor::start_index_for_explicit_exv(); i < ff_tables->active_count; ++i) {
                    for (int j = form_factor::start_index_for_explicit_exv(); j < i; ++j) {
                        table.index(i, j) = FormFactorProduct(
                            get_form_factor(static_cast<form_factor_t>(ff_indices[i])), 
                            get_form_factor(static_cast<form_factor_t>(ff_indices[j]))
                        );
                        table.index(j, i) = table.index(i, j);
                    }
                    table.index(i, i) = FormFactorProduct(
                        get_form_factor(static_cast<form_factor_t>(ff_indices[i])), 
                        get_form_factor(static_cast<form_factor_t>(ff_indices[i]))
                    );
                }
                return table;
            }
        }

        namespace cross {
            [[maybe_unused]] static lookup::table_t generate_table() {
                const auto* ff_tables = form_factor::manager::get_active_product_tables();
                auto ff_indices = ff_tables->ff_indices;
                lookup::table_t table(ff_tables->active_count, ff_tables->active_count);
                for (int i = form_factor::start_index_for_explicit_exv(); i < ff_tables->active_count; ++i) {
                    for (int j = form_factor::start_index_for_explicit_exv(); j < ff_tables->active_count; ++j) {
                        table.index(i, j) = FormFactorProduct(
                            atomic::get_form_factor(static_cast<form_factor_t>(ff_indices[i])), 
                            exv::get_form_factor(static_cast<form_factor_t>(ff_indices[j]))
                        );
                    }
                }
                return table;
            }
        }
    }
}