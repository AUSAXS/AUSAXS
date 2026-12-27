// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#pragma once

#include <hist/histogram_manager/HistogramManagerMTBase.h>

namespace ausaxs::hist {
    /**
     * @brief A histogram manager which describes both the hydration shell and the excluded volume by the solvent density around the molecule,
     *        see solvent::SolventDensity. The waters of the molecule are ignored, since they are already part of this density.
     */
    class HistogramManagerMTSolventDensity : public HistogramManagerMTBase<true, true> {
        public:
            using HistogramManagerMTBase<true, true>::HistogramManagerMTBase;

            ~HistogramManagerMTSolventDensity() override;

            /**
             * @brief Calculate only the total scattering histogram. 
             */
            std::unique_ptr<DistanceHistogram> calculate() override;

            /**
             * @brief Calculate all contributions to the scattering histogram. 
             */
            std::unique_ptr<IScatteringModel> calculate_all() override;
    };
}
