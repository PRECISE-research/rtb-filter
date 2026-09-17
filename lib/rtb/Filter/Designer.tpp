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

#ifndef rtb_Filter_Designer_tpp
#define rtb_Filter_Designer_tpp

#include <cmath>
#include <concepts>
#include <cstddef>
#include <numbers>
#include <vector>

#include "Designer.h"
#include "Types.h"

namespace rtb {
    namespace filter {

        inline std::vector<double> butterworthDampingRatios(std::size_t order) {
            const std::size_t pairCount = order / 2;
            std::vector<double> dampingRatios;
            dampingRatios.reserve(pairCount);
            // Written as 2N rather than N so that the halves of the angle are exact: the ratio in
            // the cosine is a quotient of small integers either way, and this spelling keeps the
            // (N mod 2) offset visible as the whole difference from the even-order formula.
            const double twiceOrder = 2.0 * static_cast<double>(order);
            const double oddOffset = static_cast<double>(order % 2);
            for (std::size_t k = 0; k < pairCount; ++k) {
                const double numerator = 2.0 * static_cast<double>(k) + 1.0 + oddOffset;
                dampingRatios.push_back(std::cos(std::numbers::pi * numerator / twiceOrder));
            }
            return dampingRatios;
        }

        inline std::vector<double> butterworthQualityFactors(std::size_t order) {
            std::vector<double> qualityFactors(butterworthDampingRatios(order));
            for (double& value : qualityFactors)
                value = 1.0 / (2.0 * value);
            return qualityFactors;
        }

        template <std::floating_point T>
        BiquadCoefficients<T> lowPassBiquad(double cutoffHz, double sampleRateHz, double qualityFactor) {
            const double k = std::tan(std::numbers::pi * cutoffHz / sampleRateHz);
            const double kSquared = k * k;
            const double normalisation = 1.0 / (1.0 + k / qualityFactor + kSquared);
            BiquadCoefficients<T> section;
            section.b0 = static_cast<T>(kSquared * normalisation);
            section.b1 = static_cast<T>(2.0 * kSquared * normalisation);
            section.b2 = section.b0;
            section.a1 = static_cast<T>(2.0 * (kSquared - 1.0) * normalisation);
            section.a2 = static_cast<T>((1.0 - k / qualityFactor + kSquared) * normalisation);
            return section;
        }

        template <std::floating_point T>
        BiquadCoefficients<T> firstOrderLowPassBiquad(double cutoffHz, double sampleRateHz) {
            const double k = std::tan(std::numbers::pi * cutoffHz / sampleRateHz);
            const double normalisation = 1.0 / (k + 1.0);
            BiquadCoefficients<T> section;
            section.b0 = static_cast<T>(k * normalisation);
            section.b1 = section.b0;
            section.b2 = T{ 0 };
            section.a1 = static_cast<T>((k - 1.0) * normalisation);
            section.a2 = T{ 0 };
            return section;
        }

        template <std::floating_point T>
        SosParameters<T> butterworthLowPass(std::size_t order, double cutoffHz, double sampleRateHz) {
            SosParameters<T> design;
            design.sampleRateHz = sampleRateHz;
            design.sections.reserve(order / 2 + order % 2);
            if (order % 2 == 1)
                design.sections.push_back(firstOrderLowPassBiquad<T>(cutoffHz, sampleRateHz));
            for (double qualityFactor : butterworthQualityFactors(order))
                design.sections.push_back(lowPassBiquad<T>(cutoffHz, sampleRateHz, qualityFactor));
            return design;
        }
    }// namespace filter
}// namespace rtb

#endif
