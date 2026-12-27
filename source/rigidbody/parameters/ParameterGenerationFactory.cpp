// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#include <rigidbody/parameters/ParameterGenerationFactory.h>

#include <rigidbody/parameters/UniformParameterGenerator.h>
#include <rigidbody/parameters/decay/DecayFactory.h>
#include <settings/RigidBodySettings.h>

#include <utility>

using namespace ausaxs;
using namespace ausaxs::rigidbody::parameter;

std::unique_ptr<ParameterGenerationStrategy> rigidbody::factory::create_parameter_strategy(
    observer_ptr<const Rigidbody> molecule, int iterations, const ParameterAmplitudes& amplitudes
) {
    return create_parameter_strategy(molecule, rigidbody::factory::create_decay_strategy(iterations, settings::rigidbody::DecayStrategyChoice::Linear), amplitudes);
}

std::unique_ptr<ParameterGenerationStrategy> rigidbody::factory::create_parameter_strategy(
    observer_ptr<const Rigidbody> molecule, std::unique_ptr<rigidbody::parameter::decay::DecayStrategy> decay_strategy, const ParameterAmplitudes& amplitudes
) {
    return std::make_unique<UniformParameterGenerator>(molecule, std::move(decay_strategy), amplitudes);
}
