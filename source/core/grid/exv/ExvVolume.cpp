// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#include <grid/exv/ExvVolume.h>

#include <data/Molecule.h>
#include <form_factor/lookup/ExvTableManager.h>
#include <grid/exv/RawGridExv.h>
#include <grid/exv/RawGridWithSurfaceExv.h>
#include <hist/scattering_model/ScatteringModelFraser.h>
#include <hist/scattering_model/ScatteringModelGridSurface.h>
#include <hist/scattering_model/crysol/ScatteringModelCrysol.h>
#include <hist/scattering_model/foxs/ScatteringModelFoXS.h>
#include <hist/scattering_model/pepsi/ScatteringModelPepsi.h>
#include <settings/ExvSettings.h>
#include <settings/GridSettings.h>
#include <solvent/SolventDensity.h>
#include <utility/observer_ptr.h>

#include <cassert>
#include <utility>

double ausaxs::grid::exv::get_volume_exv(observer_ptr<const data::Molecule> m, double d) {
    assert(0 < m->size_atom() && "Molecule::get_volume_exv: Cannot compute excluded volume for an empty molecule.");
    auto fraser_helper = [m] () {
        return form_factor::ExvTableManager::get_total_displaced_volume(m);
    };

    auto* grid = m->get_grid();
    switch (settings::exv::exv_method) {
        case settings::exv::ExvMethod::Simple:
        case settings::exv::ExvMethod::Average:
            return m->get_volume_grid();
        
        case settings::exv::ExvMethod::Fraser:
            return fraser_helper()*hist::ScatteringModelFraser::exv_factor(0, d);

        case settings::exv::ExvMethod::Grid: 
        case settings::exv::ExvMethod::WAXSiS: {
            // note: not equivalent to grid volume! 
            // the grid can be finer than the resolution of the excluded volume, in which case every Nth bin is used
            double exv_atoms = static_cast<double>(exv::RawGridExv::create(grid).interior.size());
            double single_vol = std::pow(settings::grid::cell_width, 3);
            return exv_atoms*single_vol;
        }

        case settings::exv::ExvMethod::GridScalable: {
            // scale the volume by the cubed factor
            double exv = static_cast<double>(exv::RawGridExv::create(grid).interior.size());
            return exv*std::pow(settings::grid::cell_width*d, 3);
        }

        case settings::exv::ExvMethod::GridSurface: {
            // scale surface volumes by the factor
            auto exv = exv::RawGridWithSurfaceExv::create(grid);
            int interior_atoms = static_cast<int>(exv.interior.size());
            int exterior_atoms = static_cast<int>(exv.surface.size());
            double interior_vol = std::pow(settings::grid::cell_width, 3);
            double exterior_vol = std::pow(settings::grid::cell_width, 3)*hist::ScatteringModelGridSurface::exv_factor(0, d);
            return interior_atoms*interior_vol + exterior_atoms*exterior_vol;
        }

        case settings::exv::ExvMethod::SolventDensity:
            return solvent::SolventDensity::create(m, settings::exv::solvent_spacing).displaced_volume();

        case settings::exv::ExvMethod::CRYSOL: {
            assert(m->size_atom() != 0 && "ExvVolume::get_volume_exv: Division by zero. The molecule has no atoms.");
            double V = fraser_helper();
            return V*hist::ScatteringModelCrysol::exv_factor(0, d, V/static_cast<double>(m->size_atom()));
        }

        case settings::exv::ExvMethod::FoXS: {
            return fraser_helper()*hist::ScatteringModelFoXS::exv_factor(0, d);
        }

        case settings::exv::ExvMethod::Pepsi: {
            return fraser_helper()*hist::ScatteringModelPepsi::exv_factor(0, d);
        }

        default: // None and Vacuum have no excluded volume; settings::validate_settings disables exv fitting for them
            assert(false && "Molecule::get_volume_exv: Unknown excluded volume method. Did you forget to add it to the switch statement?");
            std::unreachable();
    }
}