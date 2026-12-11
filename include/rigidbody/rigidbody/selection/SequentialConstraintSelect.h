// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#pragma once

#include <rigidbody/selection/BodySelectStrategy.h>

#include <cstddef>

namespace ausaxs::rigidbody::selection {
	/**
	 * @brief Sequential body selection strategy.
	 * 
	 * This selection strategy selects the bodies sequentially, including all the constraints of each body.
	 * Example: If we have the bodies A(3), B(2), C(2) where A has 3 constraints, B has 2 constraints and C has 2 constraints,
	 * 		the order of selection would be A1, A2, A3, B1, B2, C1, C2.
	 * Bodies without constraints are skipped.
	 */
	class SequentialConstraintSelect : public BodySelectStrategy {
		public: 
			/**
			 * @throws except::invalid_argument if no constraints have been declared, unless every step of the mask strategy freezes the pose.
			 */
			SequentialConstraintSelect(observer_ptr<const Rigidbody> rigidbody, std::unique_ptr<ParameterMaskStrategy> mask_strategy = std::make_unique<AllMaskStrategy>());
			~SequentialConstraintSelect() override;

			Target next(const ParameterMask& mask) override; ///< @copydoc BodySelectStrategy::next()

		private:
			int ibody = 0; 					  // The index of the body to be transformed. 
			int iconstraint = 0; 			  // The index of the constraint to be transformed.
			std::size_t isymmetry_target = 0; // Position in the drivable symmetry pool, used only under a symmetry-only mask.
	};	
}
