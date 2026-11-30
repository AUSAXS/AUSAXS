// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#include <rigidbody/controller/ControllerFactory.h>

#include <rigidbody/controller/SimpleController.h>

#include <cassert>
#include <utility>

using namespace ausaxs;
using namespace ausaxs::rigidbody;

std::unique_ptr<controller::IController> factory::create_controller(observer_ptr<Rigidbody> molecule, settings::rigidbody::ControllerChoice choice) {
    switch (choice) {
        case settings::rigidbody::ControllerChoice::Classic:
            return std::make_unique<controller::SimpleController>(molecule);
        case settings::rigidbody::ControllerChoice::Metropolis:
            assert(false && "rigidbody::factory::create_controller: Metropolis controller not implemented yet.");
            std::unreachable();
        default: 
            assert(false && "rigidbody::factory::create_controller: Unknown strategy. Did you forget to add it to the switch statement?");
            std::unreachable();
    }
}