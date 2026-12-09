// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#pragma once

#include <constants/ConstantsFwd.h>
#include <constants/ConstantsUnits.h>

#include <cassert>
#include <utility/Exceptions.h>


namespace ausaxs::constants::mass {
    /**
     * @brief Get the mass of an atom in u.
     */
    constexpr double get_mass(atom_t atom);

    namespace density {
        // The literals are the published values in g/cm^3.
        constexpr double water = 0.9982071*unit::internal::gm/unit::internal::mL; // STP
        constexpr double D2O = 1.1056*unit::internal::gm/unit::internal::mL;      // STP
        constexpr double protein = 1.35*unit::internal::gm/unit::internal::mL;
    }
}


constexpr double ausaxs::constants::mass::get_mass(atom_t atom) {
    switch(atom) {
        case atom_t::H: return 1.0079;
        case atom_t::D: return 2.0141;
        case atom_t::He: return 4.0026;
        case atom_t::Li: return 6.941;
        case atom_t::Be: return 9.0122;
        case atom_t::B: return 10.811;
        case atom_t::C: return 12.0107;
        case atom_t::N: return 14.0067;
        case atom_t::O: return 15.9994;
        case atom_t::F: return 18.9984;
        case atom_t::Ne: return 20.1797;
        case atom_t::Na: return 22.9897;
        case atom_t::Mg: return 24.305;
        case atom_t::Al: return 26.9815;
        case atom_t::Si: return 28.0855;
        case atom_t::P: return 30.9738;
        case atom_t::S: return 32.065;
        case atom_t::Cl: return 35.453;
        case atom_t::Ar: return 39.948;
        case atom_t::K: return 39.0983;
        case atom_t::Ca: return 40.078;
        case atom_t::Sc: return 44.9559;
        case atom_t::Ti: return 47.867;
        case atom_t::V: return 50.9415;
        case atom_t::Cr: return 51.9961;
        case atom_t::Mn: return 54.938;
        case atom_t::Fe: return 55.845;
        case atom_t::Co: return 58.9332;
        case atom_t::Ni: return 58.6934;
        case atom_t::Cu: return 63.546;
        case atom_t::Zn: return 65.39;
        case atom_t::Ga: return 69.723;
        case atom_t::Ge: return 72.63;
        case atom_t::As: return 74.922;
        case atom_t::Se: return 78.97;
        case atom_t::Br: return 79.904;
        case atom_t::Kr: return 83.798;
        case atom_t::Rb: return 85.468;
        case atom_t::Sr: return 87.62;
        case atom_t::Y: return 88.906;
        case atom_t::Zr: return 91.224;
        case atom_t::Nb: return 92.906;
        case atom_t::Mo: return 95.95;
        case atom_t::Tc: return 98;
        case atom_t::Ru: return 101.07;
        case atom_t::Rh: return 102.91;
        case atom_t::Pd: return 106.42;
        case atom_t::Ag: return 107.87;
        case atom_t::Cd: return 112.41;
        case atom_t::In: return 114.82;
        case atom_t::Sn: return 118.71;
        case atom_t::Sb: return 121.76;
        case atom_t::Te: return 127.6;
        case atom_t::I: return 126.904;
        case atom_t::Xe: return 131.29;
        case atom_t::Cs: return 132.91;
        case atom_t::Ba: return 137.33;
        case atom_t::Hf: return 178.49;
        case atom_t::Ta: return 180.95;
        case atom_t::W: return 183.84;
        case atom_t::Re: return 186.21;
        case atom_t::Os: return 190.23;
        case atom_t::Ir: return 192.22;
        case atom_t::Pt: return 195.08;
        case atom_t::Au: return 196.97;
        case atom_t::Tl: return 204.38;
        case atom_t::Pb: return 207.2;
        case atom_t::Bi: return 208.98;
        case atom_t::Po: return 209;
        case atom_t::M: return 0;
        case atom_t::dummy: return 1;
        case atom_t::unknown: 
            assert(false && "constants::mass::get_mass: Attempting to get mass of \"unknown\" atom type");
            [[fallthrough]];
        default: 
            throw ausaxs::except::runtime_error("constants::mass::get_mass: Missing switch case for atom type: " + std::to_string(static_cast<int>(atom)));
        return 0;
    }
}