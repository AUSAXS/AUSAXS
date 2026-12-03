// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#pragma once

#include <io/pdb/RecordType.h>

#include <optional>
#include <string>
#include <string_view>
#include <unordered_map>

namespace ausaxs::io::pdb {
    class Record {
        public: 
            virtual ~Record() = default;
            
            virtual void parse_pdb(const std::string& s) = 0;
            virtual RecordType get_type() const = 0;
            virtual std::string as_pdb() const = 0;

            /**
             * @brief Get the type of a record name. Throws a parse_error if the name is not recognized.
             */
            static RecordType get_type(const std::string& s);

            /**
             * @brief Get the type of a record name, or nothing if the name is not recognized.
             */
            static std::optional<RecordType> find_type(const std::string& s);

            /**
             * @brief Parse an integer column of the given width: decimal, or hybrid-36 for values too large for it (the PDB convention, e.g. serial A0000 = 100000).
             *        Nothing if the field is neither.
             */
            static std::optional<int> parse_integer(std::string_view field, int width);

            bool operator==(const Record&  /*rhs*/) const = default;

        private:
            // Maps PDB types to a Record. Effectively determines how they are treated by the code.
            static const std::unordered_map<std::string, RecordType> type_map;
    };
}