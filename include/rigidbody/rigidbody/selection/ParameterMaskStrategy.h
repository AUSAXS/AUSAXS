// SPDX-License-Identifier: LGPL-3.0-or-later
// Author: Kristian Lytje

#pragma once

#include <rigidbody/selection/ParameterMask.h>
#include <utility/Random.h>

#include <random>
#include <vector>

namespace ausaxs::rigidbody::selection {
    /**
     * @brief Abstract strategy that determines which transformation parameters are active each step.
     *
     * Implementations return a ParameterMask that is applied to the generated parameters
     * in BodySelectStrategy::next_masked() before they are passed to a transform strategy.
     */
    struct ParameterMaskStrategy {
        virtual ~ParameterMaskStrategy() = default;
        virtual ParameterMask next() = 0;

        /**
         * @brief Every mask next() may return.
         */
        virtual std::vector<ParameterMask> masks() const = 0;
    };

    // Every parameter component is always active.
    struct AllMaskStrategy : ParameterMaskStrategy {
        ParameterMask next() override { return ParameterMask::all(); }
        std::vector<ParameterMask> masks() const override { return {ParameterMask::all()}; }
    };

    // Only the real body transform (translation + rotation) is active.
    struct RealOnlyMaskStrategy : ParameterMaskStrategy {
        ParameterMask next() override { return ParameterMask::real_only(); }
        std::vector<ParameterMask> masks() const override { return {ParameterMask::real_only()}; }
    };

    // Only symmetry parameters (offset, axis, angle) are active.
    struct SymmetryOnlyMaskStrategy : ParameterMaskStrategy {
        ParameterMask next() override { return ParameterMask::symmetry_only(); }
        std::vector<ParameterMask> masks() const override { return {ParameterMask::symmetry_only()}; }
    };

    // Only the symmetry offset translation is active.
    struct SymmetryTranslationMaskStrategy : ParameterMaskStrategy {
        ParameterMask next() override { return ParameterMask::symmetry_only_trans(); }
        std::vector<ParameterMask> masks() const override { return {ParameterMask::symmetry_only_trans()}; }
    };

    // Only the symmetry frame orientation is active.
    struct SymmetryAxisMaskStrategy : ParameterMaskStrategy {
        ParameterMask next() override { return ParameterMask::symmetry_only_axis(); }
        std::vector<ParameterMask> masks() const override { return {ParameterMask::symmetry_only_axis()}; }
    };

    /**
     * @brief Alternates between real-transform step and symmetry-parameter step.
     *
     * Odd calls return real_only(); even calls return symmetry_only().
     * This ensures the optimizer dedicates equal attention to both parameter groups.
     */
    struct SequentialMaskStrategy : ParameterMaskStrategy {
        ParameterMask next() override {
            step_ = !step_;
            return step_ ? ParameterMask::real_only() : ParameterMask::symmetry_only();
        }
        std::vector<ParameterMask> masks() const override { return {ParameterMask::real_only(), ParameterMask::symmetry_only()}; }
        private:
            bool step_ = false;
    };

    // Alternates between real-rotation and real-translation steps.
    struct SequentialRealMaskStrategy : ParameterMaskStrategy {
        ParameterMask next() override {
            step_ = !step_;
            return step_ ? ParameterMask::real_only_rot() : ParameterMask::real_only_trans();
        }
        std::vector<ParameterMask> masks() const override { return {ParameterMask::real_only_rot(), ParameterMask::real_only_trans()}; }
        private:
            bool step_ = false;
    };

    // Alternates between symmetry-translation and symmetry-axis steps.
    struct SequentialSymmetryMaskStrategy : ParameterMaskStrategy {
        ParameterMask next() override {
            step_ = !step_;
            return step_ ? ParameterMask::symmetry_only_trans() : ParameterMask::symmetry_only_axis();
        }
        std::vector<ParameterMask> masks() const override { return {ParameterMask::symmetry_only_trans(), ParameterMask::symmetry_only_axis()}; }
        private:
            bool step_ = false;
    };

    /**
     * @brief Picks either real-only or symmetry-only uniformly at random each step.
     */
    struct RandomMaskStrategy : ParameterMaskStrategy {
        ParameterMask next() override {
            static std::uniform_int_distribution<int> coin(0, 1);
            return (coin(random::generator()) != 0) ? ParameterMask::real_only() : ParameterMask::symmetry_only();
        }
        std::vector<ParameterMask> masks() const override { return {ParameterMask::real_only(), ParameterMask::symmetry_only()}; }
    };
}
