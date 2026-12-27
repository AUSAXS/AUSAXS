// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#pragma once

#include <settings/ExportMacro.h>
#include <settings/SettingsHelper.h>

namespace ausaxs::settings {
    /// @brief Settings controlling how the excluded volume of the solute is modelled.
    struct EXPORT exv {
        /// @brief The available excluded-volume models. See each value for its trade-offs.
        enum class ExvMethod {
            // The simple method where the total charge of the excluded volume is subtracted from the atoms
            // An effective form factor of exp(-q*q) is used for all atoms
            Simple,

            // Equivalent to the simple method, except atoms now have their own individual form factors
            // The excluded volume contribution can be directly scaled by some factor
            Average,

            //? All following methods use individual atomic form factors

            // The excluded volume is modeled using a Gaussian spherical form factor at each atomic position,
            // with a radius dependent on the displaced volume of the atomic species.
            Fraser,

            // A regular grid is used to model a completely homogeneous excluded volume.
            // The grid cells share a single Gaussian spherical form factor, with a radius dependent on the cell volume.
            Grid,

            // Similar to the Grid method, except the occupied grid cells are marked as either interior or surface.
            // The volume of only the surface cells can then be fitted in a similar manner to the Fraser method.
            GridSurface,

            // Similar to the Grid method, except the cell width can be stretched to fit the excluded volume.
            GridScalable,

            // Mimic of the CRYSOL Fraser implementation.
            CRYSOL,

            // Mimic of the FoXS Fraser implementation.
            FoXS,

            // Mimic of the Pepsi Fraser implementation.
            Pepsi,

            // Mimic of the WAXSiS implementation, where the excluded volume covers the entire envelope.
            WAXSiS,

            // The solvent density around the molecule, as tabulated from molecular dynamics simulations. This describes the hydration shell and 
            // the excluded volume at once, including the fluctuations of the water, so nothing is fitted and no hydration shell is generated.
            SolventDensity,

            // Disable excluded volume modeling. The atoms are point scatterers with their weights and the effective form factor exp(-q*q).
            None,

            // The vacuum scattering of the atoms, without any excluded volume contribution.
            Vacuum
        };
        static Setting<ExvMethod> exv_method; // The method used to model the excluded volume.

        /// @brief The available sets of per-atom displaced solvent volumes.
        enum class ExvSet { //NOLINT
            Traube,                         // Traube 1895 as used by CRYSOL, Pepsi-SAXS & FoXS
            Voronoi_implicit_H,             // Voronoi volume with implicit hydrogens from Schaefer et al.
            Voronoi_explicit_H,             // Voronoi volume with explicit hydrogens from Schaefer et al.
            MinimumFluctutation_implicit_H, // Minimum fluctuation volume with implicit hydrogens from Schaefer et al.
            MinimumFluctutation_explicit_H, // Minimum fluctuation volume with explicit hydrogens from Schaefer et al.
            vdw,                            // Volumes calculated from the van der Waals radii

            //? Custom displaced volume set. Make sure to define it first with form_factor::storage::detail::set_custom_displaced_volume_set
            Custom,

            //! Keep this in sync with form_factor::ExvTableManager::get_default_exv_table.
            Default = MinimumFluctutation_implicit_H // Default displaced volume set
        };
        static Setting<ExvSet> exv_set;

        static Setting<double> solvent_spacing; // The lattice spacing of the solvent density model in Å. Wide angles require at most 1 Å.
    };
}