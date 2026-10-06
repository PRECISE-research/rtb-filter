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

#ifndef rtb_Filter_TensorSample_tpp
#define rtb_Filter_TensorSample_tpp

#include <concepts>
#include <stdexcept>
#include <string>
#include <vector>

#include <torch/torch.h>

#include "TensorSample.h"

namespace rtb {
    namespace filter {

        template <Sample T>
        SosParameters<T> convertParameters(const SosParameters<double>& design, const torch::TensorOptions& options) {
            if constexpr (std::same_as<T, double>) {
                return design;
            } else {
                SosParameters<T> converted;
                converted.sampleRateHz = design.sampleRateHz;
                converted.sections.reserve(design.sections.size());
                if constexpr (std::floating_point<T>) {
                    for (const BiquadCoefficients<double>& c : design.sections)
                        converted.sections.push_back(BiquadCoefficients<T>{ static_cast<T>(c.b0), static_cast<T>(c.b1),
                                                                            static_cast<T>(c.b2), static_cast<T>(c.a1),
                                                                            static_cast<T>(c.a2) });
                } else {
                    // Options that name no dtype would give torch's default dtype, normally kFloat,
                    // where the default argument says kDouble.
                    const torch::TensorOptions resolved = options.has_dtype() ? options : options.dtype(torch::kDouble);
                    const c10::ScalarType dtype = resolved.dtype().toScalarType();
                    if (!c10::isFloatingType(dtype))
                        throw std::invalid_argument(std::string("convertParameters: options must name a "
                                                                "floating-point dtype, got k")
                                                    + c10::toString(dtype));
                    for (const BiquadCoefficients<double>& c : design.sections)
                        converted.sections.push_back(BiquadCoefficients<T>{
                            torch::tensor(c.b0, resolved), torch::tensor(c.b1, resolved), torch::tensor(c.b2, resolved),
                            torch::tensor(c.a1, resolved), torch::tensor(c.a2, resolved) });
                }
                return converted;
            }
        }
    }// namespace filter
}// namespace rtb

#endif
