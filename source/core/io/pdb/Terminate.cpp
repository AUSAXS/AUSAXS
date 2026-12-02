// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#ifdef _MSC_VER
    #pragma warning(disable:4996) // disable sscanf deprecation warning on MSVC
#endif

#include <io/pdb/Terminate.h>
#include <utility/Exceptions.h>
#include <utility/StringUtils.h>

#include <cassert>
#include <iomanip>
#include <sstream>
#include <string>

using namespace ausaxs;
using namespace ausaxs::io::pdb;
using std::left, std::right, std::setw;

Terminate::Terminate(int serial, std::string resName, char chainID, int resSeq, std::string iCode) 
    : serial(serial), resSeq(resSeq), resName(std::move(resName)), iCode(std::move(iCode)), chainID(std::move(chainID)) 
{}

RecordType Terminate::get_type() const {return RecordType::TERMINATE;}

std::string Terminate::get() const {return as_pdb();}

void Terminate::parse_pdb(const std::string& s) {
    if (s.size() < 26) {return;} // sometimes the terminate record consists only of "TER   "

    // http://www.wwpdb.org/documentation/file-format-content/format33/sect9.html#TER

    //                   RN SE S1 RN S2 CI RS iC
    //                   0     1     2        
    //                   0  6  1  8  0  1  2  6  7  
    const char* const form = "%6c%5c%6c%3c%1c%1c%4c%1c";
    std::string recName = "      ", serial = "     ", space1 = "      ", resName = "   ", space2 = " ", resSeq = "    ", iCode = " ";
    char chainID;
    sscanf(s.c_str(), form, recName.data(), serial.data(), space1.data(), resName.data(), 
        space2.data(), &chainID, resSeq.data(), iCode.data());

    // sanity check: the reader only dispatches TER records here
    assert(Record::get_type(recName) == RecordType::TERMINATE && "Terminate::parse_pdb: input string is not \"TER   \".");

    // remove any spaces
    if (space2[0] != ' ') {resName += space2;} // CHARMM and NAMD write four-character residue names (TIP3, POPC) into column 21
    serial = utility::remove_all(serial, " ");
    resSeq = utility::remove_all(resSeq, " ");

    // set all of the properties
    try {
        this->serial = std::stoi(serial);
        this->resName = std::move(resName);
        this->chainID = chainID;
        this->resSeq = std::stoi(resSeq);
        this->iCode = std::move(iCode);
    } catch (const std::exception&) { // catch conversion errors and output a more meaningful error message
        throw except::parse_error("Terminate::parse_pdb: Invalid field values in line \"" + s + "\".");
    }
}

std::string Terminate::as_pdb() const {
    std::stringstream ss;
    //                   RN SE S1 RN S2 CI RS iC
    //                   0     1     2        
    //                   0  6  1  8  0  1  2  6  7  
    //           format "%6c%5c%7c%2c%1c%1c%4c%1c"
    ss << left << setw(6) << "TER   "                // 1 - 6
        << right << setw(5) << serial                // 7 - 11
        << "      "                                  // 12 - 17
        << right << setw(3) << resName               // 18 - 20
        << (resName.size() < 4 ? " " : "")           // 21: blank unless the name has four characters
        << left << setw(1) << chainID                // 22
        << right << setw(4) << resSeq                // 23 - 26
        << right << setw(1) << iCode                 // 27
        << setw(53) << "                                                     " // 80
        << std::endl;
    return ss.str();
}

void Terminate::set_serial(const int serial) {this->serial = serial;}

bool Terminate::operator==(const Terminate& rhs) const = default;