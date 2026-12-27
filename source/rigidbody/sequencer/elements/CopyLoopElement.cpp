// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#include <rigidbody/sequencer/elements/CopyLoopElement.h>

#include <rigidbody/sequencer/elements/LoopElement.h>

using namespace ausaxs::rigidbody::sequencer; 

CopyLoopElement::CopyLoopElement(observer_ptr<LoopElement> owner, observer_ptr<LoopElement> target) : RunPhaseGuard(owner), owner(owner), target(target) {}

CopyLoopElement::~CopyLoopElement() = default;

void CopyLoopElement::run() {
    target->run();
}

int CopyLoopElement::_count_optimization_steps(int multiplier, int depth) const {
    return target->_count_optimization_steps(multiplier, depth);
}

void CopyLoopElement::_check_steps(std::vector<detail::StepSettings>& settings, int depth) const {
    target->_check_steps(settings, depth);
}
