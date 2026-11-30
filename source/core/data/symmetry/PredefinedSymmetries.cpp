// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#include <data/symmetry/PredefinedSymmetries.h>

#include <data/symmetry/CompositeSymmetry.h>
#include <data/symmetry/CyclicSymmetry.h>
#include <data/symmetry/DihedralSymmetry.h>
#include <data/symmetry/IcosahedralSymmetry.h>
#include <data/symmetry/OctahedralSymmetry.h>
#include <data/symmetry/PlanarDihedralSymmetry.h>
#include <data/symmetry/PointSymmetry.h>
#include <data/symmetry/ReferenceSymmetry.h>
#include <data/symmetry/TetrahedralSymmetry.h>
#include <utility/Exceptions.h>
#include <utility/StringUtils.h>

#include <cassert>
#include <numbers>
#include <utility>

std::unique_ptr<ausaxs::symmetry::ISymmetry> ausaxs::symmetry::get(type t) {
    switch (t) {
        case type::c2:
            return std::make_unique<CyclicSymmetry>(
                CyclicSymmetry::Relation{{0, 0, 0}},
                CyclicSymmetry::Repeat{{0, 0, 1}, std::numbers::pi},
                1
            );
        case type::c3:
            return std::make_unique<CyclicSymmetry>(
                CyclicSymmetry::Relation{{0, 0, 0}},
                CyclicSymmetry::Repeat{{0, 0, 1}, 2*std::numbers::pi/3},
                2
            );
        case type::c4:
            return std::make_unique<CyclicSymmetry>(
                CyclicSymmetry::Relation{{0, 0, 0}},
                CyclicSymmetry::Repeat{{0, 0, 1}, 2*std::numbers::pi/4},
                3
            );
        case type::c5:
            return std::make_unique<CyclicSymmetry>(
                CyclicSymmetry::Relation{{0, 0, 0}},
                CyclicSymmetry::Repeat{{0, 0, 1}, 2*std::numbers::pi/5},
                4
            );
        case type::c6:
            return std::make_unique<CyclicSymmetry>(
                CyclicSymmetry::Relation{{0, 0, 0}},
                CyclicSymmetry::Repeat{{0, 0, 1}, 2*std::numbers::pi/6},
                5
            );
        case type::c7:
            return std::make_unique<CyclicSymmetry>(
                CyclicSymmetry::Relation{{0, 0, 0}},
                CyclicSymmetry::Repeat{{0, 0, 1}, 2*std::numbers::pi/7},
                6
            );
        case type::c8:
            return std::make_unique<CyclicSymmetry>(
                CyclicSymmetry::Relation{{0, 0, 0}},
                CyclicSymmetry::Repeat{{0, 0, 1}, 2*std::numbers::pi/8},
                7
            );
        case type::c9:
            return std::make_unique<CyclicSymmetry>(
                CyclicSymmetry::Relation{{0, 0, 0}},
                CyclicSymmetry::Repeat{{0, 0, 1}, 2*std::numbers::pi/9},
                8
            );
        case type::c10:
            return std::make_unique<CyclicSymmetry>(
                CyclicSymmetry::Relation{{0, 0, 0}},
                CyclicSymmetry::Repeat{{0, 0, 1}, 2*std::numbers::pi/10},
                9
            );
        case type::c11:
            return std::make_unique<CyclicSymmetry>(
                CyclicSymmetry::Relation{{0, 0, 0}},
                CyclicSymmetry::Repeat{{0, 0, 1}, 2*std::numbers::pi/11},
                10
            );
        case type::c12:
            return std::make_unique<CyclicSymmetry>(
                CyclicSymmetry::Relation{{0, 0, 0}},
                CyclicSymmetry::Repeat{{0, 0, 1}, 2*std::numbers::pi/12},
                11
            );
        case type::c13:
            return std::make_unique<CyclicSymmetry>(
                CyclicSymmetry::Relation{{0, 0, 0}},
                CyclicSymmetry::Repeat{{0, 0, 1}, 2*std::numbers::pi/13},
                12
            );
        case type::c14:
            return std::make_unique<CyclicSymmetry>(
                CyclicSymmetry::Relation{{0, 0, 0}},
                CyclicSymmetry::Repeat{{0, 0, 1}, 2*std::numbers::pi/14},
                13
            );
        case type::c15:
            return std::make_unique<CyclicSymmetry>(
                CyclicSymmetry::Relation{{0, 0, 0}},
                CyclicSymmetry::Repeat{{0, 0, 1}, 2*std::numbers::pi/15},
                14
            );
        case type::c16:
            return std::make_unique<CyclicSymmetry>(
                CyclicSymmetry::Relation{{0, 0, 0}},
                CyclicSymmetry::Repeat{{0, 0, 1}, 2*std::numbers::pi/16},
                15
            );
        case type::p2:
            return std::make_unique<PointSymmetry>(
                Vector3<double>{0, 0, 0},
                Vector3<double>{0, 0, 0}
            );
        case type::tetrahedral:
            return std::make_unique<TetrahedralSymmetry>();
        case type::octahedral:
            return std::make_unique<OctahedralSymmetry>();
        case type::icosahedral:
            return std::make_unique<IcosahedralSymmetry>();
        case type::d2:  return std::make_unique<DihedralSymmetry<2>>();
        case type::d3:  return std::make_unique<DihedralSymmetry<3>>();
        case type::d4:  return std::make_unique<DihedralSymmetry<4>>();
        case type::d5:  return std::make_unique<DihedralSymmetry<5>>();
        case type::d6:  return std::make_unique<DihedralSymmetry<6>>();
        case type::d7:  return std::make_unique<DihedralSymmetry<7>>();
        case type::d8:  return std::make_unique<DihedralSymmetry<8>>();
        case type::d9:  return std::make_unique<DihedralSymmetry<9>>();
        case type::d10: return std::make_unique<DihedralSymmetry<10>>();
        case type::d11: return std::make_unique<DihedralSymmetry<11>>();
        case type::d12: return std::make_unique<DihedralSymmetry<12>>();
        case type::d13: return std::make_unique<DihedralSymmetry<13>>();
        case type::d14: return std::make_unique<DihedralSymmetry<14>>();
        case type::d15: return std::make_unique<DihedralSymmetry<15>>();
        case type::d16: return std::make_unique<DihedralSymmetry<16>>();
        case type::dp2:  return std::make_unique<PlanarDihedralSymmetry<2>>();
        case type::dp3:  return std::make_unique<PlanarDihedralSymmetry<3>>();
        case type::dp4:  return std::make_unique<PlanarDihedralSymmetry<4>>();
        case type::dp5:  return std::make_unique<PlanarDihedralSymmetry<5>>();
        case type::dp6:  return std::make_unique<PlanarDihedralSymmetry<6>>();
        case type::dp7:  return std::make_unique<PlanarDihedralSymmetry<7>>();
        case type::dp8:  return std::make_unique<PlanarDihedralSymmetry<8>>();
        case type::dp9:  return std::make_unique<PlanarDihedralSymmetry<9>>();
        case type::dp10: return std::make_unique<PlanarDihedralSymmetry<10>>();
        case type::dp11: return std::make_unique<PlanarDihedralSymmetry<11>>();
        case type::dp12: return std::make_unique<PlanarDihedralSymmetry<12>>();
        case type::dp13: return std::make_unique<PlanarDihedralSymmetry<13>>();
        case type::dp14: return std::make_unique<PlanarDihedralSymmetry<14>>();
        case type::dp15: return std::make_unique<PlanarDihedralSymmetry<15>>();
        case type::dp16: return std::make_unique<PlanarDihedralSymmetry<16>>();
        default:
            assert(false && "Unknown symmetry type.");
            std::unreachable();
    }
}

ausaxs::symmetry::type ausaxs::symmetry::get(std::string_view name) {
    if (name.empty()) {throw except::runtime_error("symmetry::get: Symmetry name cannot be empty.");}
    if (name == "c2") {return type::c2;}
    if (name == "c3") {return type::c3;}
    if (name == "c4") {return type::c4;}
    if (name == "c5") {return type::c5;}
    if (name == "c6") {return type::c6;}
    if (name == "c7") {return type::c7;}
    if (name == "c8") {return type::c8;}
    if (name == "c9") {return type::c9;}
    if (name == "c10") {return type::c10;}
    if (name == "c11") {return type::c11;}
    if (name == "c12") {return type::c12;}
    if (name == "c13") {return type::c13;}
    if (name == "c14") {return type::c14;}
    if (name == "c15") {return type::c15;}
    if (name == "c16") {return type::c16;}
    if (name == "p2") {return type::p2;}
    if (name == "t" || name == "tetrahedral") {return type::tetrahedral;}
    if (name == "o" || name == "octahedral")  {return type::octahedral;}
    if (name == "i" || name == "icosahedral") {return type::icosahedral;}
    if (name == "d2")  {return type::d2;}
    if (name == "d3")  {return type::d3;}
    if (name == "d4")  {return type::d4;}
    if (name == "d5")  {return type::d5;}
    if (name == "d6")  {return type::d6;}
    if (name == "d7")  {return type::d7;}
    if (name == "d8")  {return type::d8;}
    if (name == "d9")  {return type::d9;}
    if (name == "d10") {return type::d10;}
    if (name == "d11") {return type::d11;}
    if (name == "d12") {return type::d12;}
    if (name == "d13") {return type::d13;}
    if (name == "d14") {return type::d14;}
    if (name == "d15") {return type::d15;}
    if (name == "d16") {return type::d16;}
    if (name == "dp2")  {return type::dp2;}
    if (name == "dp3")  {return type::dp3;}
    if (name == "dp4")  {return type::dp4;}
    if (name == "dp5")  {return type::dp5;}
    if (name == "dp6")  {return type::dp6;}
    if (name == "dp7")  {return type::dp7;}
    if (name == "dp8")  {return type::dp8;}
    if (name == "dp9")  {return type::dp9;}
    if (name == "dp10") {return type::dp10;}
    if (name == "dp11") {return type::dp11;}
    if (name == "dp12") {return type::dp12;}
    if (name == "dp13") {return type::dp13;}
    if (name == "dp14") {return type::dp14;}
    if (name == "dp15") {return type::dp15;}
    if (name == "dp16") {return type::dp16;}
    throw except::runtime_error("symmetry::get: Unknown symmetry name \"" + std::string(name) + "\".");
}

std::unique_ptr<ausaxs::symmetry::ISymmetry> ausaxs::symmetry::create(std::string_view name) {
    std::string lc = utility::to_lowercase(name);
    // a hyphen denotes a nested composite: the first part is the inner symmetry, the remainder (recursively parsed) the outer one
    if (auto pos = lc.find('-'); pos != std::string_view::npos) {
        std::string left = lc.substr(0, pos), right = lc.substr(pos + 1);
        return std::make_unique<CompositeSymmetry>(create(left), create(right));
    }
    return get(get(lc));
}

bool ausaxs::symmetry::is_optimizable(const ISymmetry& sym) {
    if (const auto* comp = dynamic_cast<const CompositeSymmetry*>(&sym)) {
        return is_optimizable(*comp->inner) && is_optimizable(*comp->outer);
    }
    // a ReferenceSymmetry only wraps its base; descend into it exactly as symmetry::for_each_leaf does, so a symmetry shared by several bodies is judged by
    // the parameters it actually drives. Its counterpart ReferenceSymmetryView deliberately falls through to false: it forwards to the primary's object and
    // exposes no parameters of its own, so driving it would be a silent no-op.
    if (const auto* ref = dynamic_cast<const ReferenceSymmetry*>(&sym)) {
        return is_optimizable(*ref->base);
    }
    return (dynamic_cast<const PointSymmetry*>(&sym) != nullptr)
        || (dynamic_cast<const CyclicSymmetry*>(&sym) != nullptr)
        || (dynamic_cast<const IPolyhedralSymmetry*>(&sym) != nullptr);
}
