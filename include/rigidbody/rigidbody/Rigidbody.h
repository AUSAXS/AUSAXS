// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#pragma once

#include <data/Molecule.h>
#include <fitter/FitterFwd.h>
#include <rigidbody/RigidbodyFwd.h>
#include <rigidbody/controller/IController.h>

#include <memory>

namespace ausaxs::rigidbody {
	struct Rigidbody {
        Rigidbody(Rigidbody&& other) noexcept ;
        Rigidbody& operator=(Rigidbody&& other) noexcept ;
        Rigidbody(data::Molecule&& molecule);
        ~Rigidbody();

        data::Molecule molecule;
        std::unique_ptr<constraints::ConstraintManager> constraints;
        std::unique_ptr<controller::IController> controller;
        std::unique_ptr<detail::SystemSpecification> conformation;

        // the symmetry slots the optimizer may drive. Derived from the molecule and rebuilt lazily, so anything adding or removing a body or one of their
        // declared symmetries must call SymmetryTargets::invalidate().
        std::unique_ptr<selection::SymmetryTargets> symmetry_targets;

        // the following are shared because they may be owned by the sequencer
        std::shared_ptr<selection::BodySelectStrategy> body_selector;
        std::shared_ptr<transform::TransformStrategy> transformer;
        std::shared_ptr<parameter::ParameterGenerationStrategy> parameter_generator;

        /**
         * @brief Bring the grid up to date with the current conformation: rebuild it if the molecule no longer fits, and
         *        otherwise add back the bodies removed from it. Afterwards the grid holds every body exactly once.
         */
        void refresh_grid();
    };
}