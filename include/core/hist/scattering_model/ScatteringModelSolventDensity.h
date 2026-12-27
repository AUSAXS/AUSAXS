// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#pragma once

#include <hist/distribution/WeightedDistribution2D.h>
#include <hist/scattering_model/ScatteringModelNoExv.h>
#include <solvent/SolventScattering.h>
#include <utility/TypeTraits.h>

namespace ausaxs::hist {
    /**
     * @brief The atoms in vacuum together with the solvent density around them, which is measured relative to the bulk solvent. 
     *
     * The solvent describes the excluded volume and the hydration shell at once and has no free parameters. It is reported as the excluded 
     * volume, whose amplitude is the negative of the solvent amplitude, so the hydration profiles are empty.
     */
    class ScatteringModelSolventDensity : public ScatteringModelNoExv {
        public:
            /**
             * @param d The arguments of ScatteringModelNoExv, i.e. the distributions of the atoms. The water distributions must be empty.
             * @param p_as The atom-solvent distribution for each form factor type, with each pair weighted by the solvent density and counted once.
             * @param spacing The lattice spacing of the solvent density in Å.
             * @param solvent The scattering of the solvent with itself.
             */
            ScatteringModelSolventDensity(
                hist::Distribution3D<hist::Shape::Triangular>&& p_aa, 
                hist::Distribution2D&& p_aw, 
                hist::Distribution1D&& p_ww,
                std::vector<double>&& self_aa,
                double self_ww,
                hist::WeightedDistribution1D&& p_tot,
                hist::WeightedDistribution2D&& p_as,
                double spacing,
                solvent::SolventScattering&& solvent
            );

        protected:
            void cache_refresh_intensity_exv(const std::vector<double>& cx, bool cw_changed, bool cx_changed) const override;
            std::vector<double> debye_transform_direct(const std::vector<double>& q) const override;

        private:
            struct SolventTerms {double atom_solvent, solvent_solvent;};

            /**
             * @brief Evaluate the scattering of the solvent with the atoms and with itself.
             */
            SolventTerms evaluate_solvent(double q) const;

            hist::WeightedDistribution2D p_as;
            double spacing;
            solvent::SolventScattering solvent;
    };
    static_assert(supports_nothrow_move_v<ScatteringModelSolventDensity>, "ScatteringModelSolventDensity should support nothrow move semantics.");
}
