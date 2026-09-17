/* -------------------------------------------------------------------------- *
 * Copyright (c) 2010-2016 C. Pizzolato, M. Reggiani                          *
 *                                                                            *
 * Licensed under the Apache License, Version 2.0 (the "License");            *
 * you may not use this file except in compliance with the License.           *
 * You may obtain a copy of the License at:                                   *
 * http://www.apache.org/licenses/LICENSE-2.0                                 *
 *                                                                            *
 * Unless required by applicable law or agreed to in writing, software        *
 * distributed under the License is distributed on an "AS IS" BASIS,          *
 * WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.   *
 * See the License for the specific language governing permissions and        *
 * limitations under the License.                                             *
 * -------------------------------------------------------------------------- */

#ifndef Signals_h
#define Signals_h

#include <cmath>
#include <cstddef>
#include <numbers>
#include <vector>

namespace rtb {
    namespace test {

        // The test signals. They are built here rather than in each test file so that two suites
        // comparing against the same golden are driving the filter with the same samples.
        //
        // Every generator takes its sizes as std::size_t and produces exactly `count` samples, and
        // every one of them is a template on the sample type so that the float instantiations are
        // driven by the same code as the double ones.

        template <typename T>
        [[nodiscard]] std::vector<T> makeConstant(std::size_t count, T value) {
            return std::vector<T>(count, value);
        }

        // Zero up to stepIndex, then amplitude. stepIndex == 0 is the plain unit step.
        template <typename T>
        [[nodiscard]] std::vector<T> makeStep(std::size_t count, std::size_t stepIndex, T amplitude) {
            std::vector<T> samples(count, T{});
            for (std::size_t i = stepIndex; i < count; ++i)
                samples[i] = amplitude;
            return samples;
        }

        template <typename T>
        [[nodiscard]] std::vector<T> makeImpulse(std::size_t count, std::size_t impulseIndex, T amplitude) {
            std::vector<T> samples(count, T{});
            if (impulseIndex < count)
                samples[impulseIndex] = amplitude;
            return samples;
        }

        template <typename T>
        [[nodiscard]] std::vector<T> makeRamp(std::size_t count, T slopePerSample, T intercept) {
            std::vector<T> samples(count);
            for (std::size_t i = 0; i < count; ++i)
                samples[i] = intercept + slopePerSample * static_cast<T>(i);
            return samples;
        }

        // Sampled at i/sampleRateHz, so the phase is exact at every i rather than accumulated.
        template <typename T>
        [[nodiscard]] std::vector<T> makeSine(std::size_t count, double frequencyHz, double sampleRateHz,
                                              T amplitude, double phaseRad) {
            std::vector<T> samples(count);
            const double radiansPerSample = 2.0 * std::numbers::pi * frequencyHz / sampleRateHz;
            for (std::size_t i = 0; i < count; ++i)
                samples[i] = amplitude * static_cast<T>(std::sin(radiansPerSample * static_cast<double>(i) + phaseRad));
            return samples;
        }

        // The goldens are double arrays whatever the sample type under test, so this is the one
        // place the narrowing to float happens and the one place it has to be explicit.
        template <typename T>
        [[nodiscard]] std::vector<T> fromGolden(const double* values, std::size_t count) {
            std::vector<T> samples(count);
            for (std::size_t i = 0; i < count; ++i)
                samples[i] = static_cast<T>(values[i]);
            return samples;
        }
    }// namespace test
}// namespace rtb

#endif
