// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#include <io/pdb/Record.h>

#include <utility/Exceptions.h>
#include <utility/StringUtils.h>

#include <charconv>

using namespace ausaxs;
using namespace ausaxs::io::pdb;

std::optional<RecordType> Record::find_type(const std::string& s) {
    auto str = utility::remove_all(s, " \r"); // remove any space or carriage returns, since programs are inconsistent with the spacing after e.g. END or TER
    if (auto it = type_map.find(str); it != type_map.end()) {return it->second;}
    return std::nullopt;
}

RecordType Record::get_type(const std::string& s) {
    if (auto type = find_type(s)) {return *type;}
    throw except::parse_error("Record::get_type: Could not determine type \"" + s + "\"");
}

std::optional<int> Record::parse_integer(std::string_view field, int width) {
    int value = 0;
    if (auto [end, ec] = std::from_chars(field.data(), field.data()+field.size(), value); ec == std::errc() && end == field.data()+field.size()) {return value;}
    if (static_cast<int>(field.size()) != width) {return std::nullopt;}

    // hybrid-36: base 36 with upper-case digits continues after the largest decimal, then base 36 with lower-case digits
    bool upper = 'A' <= field[0] && field[0] <= 'Z';
    if (!upper && !('a' <= field[0] && field[0] <= 'z')) {return std::nullopt;}
    char first_letter = upper ? 'A' : 'a';
    long long v = 0, block = 1;
    for (char c : field) {
        int digit;
        if ('0' <= c && c <= '9')                                  {digit = c - '0';}
        else if (first_letter <= c && c <= first_letter + 25)      {digit = c - first_letter + 10;}
        else                                                       {return std::nullopt;}
        v = 36*v + digit;
    }
    for (int i = 1; i < width; ++i) {block *= 36;}
    long long decimal_max = 1;
    for (int i = 0; i < width; ++i) {decimal_max *= 10;}
    return static_cast<int>(v + (upper ? -10 : 16)*block + decimal_max);
}

// Maps PDB types to a Record. Effectively determines how they are treated by the code.
//      ATOMs will be converted to an Atom object. 
//      TERMINATE will be parsed as a Terminate statement. 
//      All HEADERs will be combined into a single string. HEADERs must always be above the ATOM section.
//      FOOTERs are treated identically to HEADERs, but must always be after the ATOM section.
//      NOTYPEs are ignored. 
const std::unordered_map<std::string, RecordType> Record::type_map = {
    {"ATOM"  , RecordType::ATOM}, {"HETATM", RecordType::ATOM},

    {"TER"   , RecordType::TERMINATE}, 

    {"HEADER", RecordType::HEADER}, {"TITLE" , RecordType::HEADER}, {"COMPND", RecordType::HEADER}, {"SOURCE", RecordType::HEADER}, 
    {"KEYWDS", RecordType::HEADER}, {"EXPDTA", RecordType::HEADER}, {"AUTHOR", RecordType::HEADER}, {"REVDAT", RecordType::HEADER}, 
    {"JRNL"  , RecordType::HEADER}, {"REMARK", RecordType::HEADER}, {"DBREF" , RecordType::HEADER}, {"SEQRES", RecordType::HEADER}, 
    {"FORMUL", RecordType::HEADER}, {"HELIX" , RecordType::HEADER}, {"SHEET" , RecordType::HEADER}, {"SSBOND", RecordType::HEADER}, 
    {"CRYST1", RecordType::HEADER}, {"ORIGX1", RecordType::HEADER}, {"ORIGX2", RecordType::HEADER}, {"ORIGX3", RecordType::HEADER}, 
    {"SCALE1", RecordType::HEADER}, {"SCALE2", RecordType::HEADER}, {"SCALE3", RecordType::HEADER}, {"HET"   , RecordType::HEADER}, 
    {"HETNAM", RecordType::HEADER}, {"HETSYN", RecordType::HEADER}, {"FORMUL", RecordType::HEADER}, {"CISPEP", RecordType::HEADER}, 
    {"SITE"  , RecordType::HEADER}, {"SEQADV", RecordType::HEADER}, {"LINK"  , RecordType::HEADER}, {"MODEL" , RecordType::HEADER}, 
    {"LINKR" , RecordType::HEADER}, {"SPRSDE", RecordType::HEADER}, {"MODRES", RecordType::HEADER}, {"MTRIX1", RecordType::HEADER}, 
    {"MTRIX2", RecordType::HEADER}, {"MTRIX3", RecordType::HEADER}, {"DBREF1", RecordType::HEADER}, {"DBREF2", RecordType::HEADER},
    {"CAVEAT", RecordType::HEADER},

    {"CONECT", RecordType::FOOTER}, {"MASTER", RecordType::FOOTER}, {"END"   , RecordType::FOOTER}, {"ENDMDL", RecordType::FOOTER},

    {"ANISOU", RecordType::NOTYPE}
};