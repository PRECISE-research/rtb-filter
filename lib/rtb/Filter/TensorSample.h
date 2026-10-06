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

#ifndef rtb_Filter_TensorSample_h
#define rtb_Filter_TensorSample_h

#include <concepts>
#include <cstddef>
#include <cstdint>
#include <iomanip>
#include <limits>
#include <optional>
#include <ostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <torch/torch.h>

#include "Sample.h"
#include "Types.h"

// THE ONLY HEADER THAT INCLUDES LIBTORCH, and the switch that lets Biquad and SosFilter run on
// torch::Tensor. Nothing else includes it and All.h leaves it out, so a consumer that never names it
// compiles exactly as without torch; one that does must link torch, and must include this before it
// names a tensor filter.
//
// At torch::Tensor every element of a sample is filtered as an independent double filter would
// filter it, bit for bit at kDouble on the CPU, and the coefficients are tensors too, so gradients
// reach both. What does not carry over from the floating-point contract: the sample loop throws
// (torch errors, and a sample of another layout than the one the filter was primed with) and
// allocates, and getResponseAt and toTransferFunction are not declared.

namespace rtb {
    namespace filter {

        template <>
        inline constexpr bool isTensorSample<torch::Tensor> = true;

        // Undefined handles, not the identity section: a default would have to allocate, and pick a
        // dtype and a device for the caller. convertParameters is how a design arrives.
        template <>
        struct BiquadCoefficients<torch::Tensor> {
            torch::Tensor b0, b1, b2, a1, a2;
        };

        // The operations the tensor branches of Biquad and SosFilter call. Those branches name no torch
        // symbol, so that they compile in a build without torch, where this is never defined.
        template <>
        struct TensorOps<torch::Tensor> {
            using Tensor = torch::Tensor;

            [[nodiscard]] static Tensor isFinite(const Tensor& x) { return torch::isfinite(x); }

            [[nodiscard]] static bool allTrue(const Tensor& mask) {
                torch::NoGradGuard noGrad;
                return mask.all().item<bool>();
            }

            [[nodiscard]] static Tensor where(const Tensor& condition, const Tensor& whenTrue,
                                              const Tensor& whenFalse) {
                return torch::where(condition, whenTrue, whenFalse);
            }

            [[nodiscard]] static Tensor zerosLike(const Tensor& like) { return torch::zeros_like(like); }
            [[nodiscard]] static Tensor detach(const Tensor& x) { return x.detach(); }
            [[nodiscard]] static bool isDefined(const Tensor& x) { return x.defined(); }
            [[nodiscard]] static bool isFloatingPoint(const Tensor& x) { return x.defined() && x.is_floating_point(); }

            [[nodiscard]] static bool sameKind(const Tensor& a, const Tensor& b) {
                return a.scalar_type() == b.scalar_type() && a.device() == b.device();
            }

            [[nodiscard]] static bool sameLayout(const Tensor& a, const Tensor& b) {
                return a.sizes() == b.sizes() && sameKind(a, b);
            }

            // Whether operand op sample has the sample's shape: trailing dimensions equal or 1, and no
            // more of them than the sample has.
            [[nodiscard]] static bool broadcastsOnto(const Tensor& operand, const Tensor& sample) {
                if (operand.dim() > sample.dim())
                    return false;
                for (std::int64_t d = 1; d <= operand.dim(); ++d) {
                    const std::int64_t size = operand.size(-d);
                    if (size != 1 && size != sample.size(-d))
                        return false;
                }
                return true;
            }

            [[nodiscard]] static bool allZero(const Tensor& x) {
                torch::NoGradGuard noGrad;
                return (x == 0).all().item<bool>();
            }

            // Flat, row-major.
            [[nodiscard]] static std::optional<std::int64_t> firstFalse(const Tensor& mask) {
                torch::NoGradGuard noGrad;
                const Tensor falseAt = mask.reshape(-1).logical_not().nonzero();
                if (falseAt.size(0) == 0)
                    return std::nullopt;
                return falseAt[0][0].item<std::int64_t>();
            }

            [[nodiscard]] static double valueAt(const Tensor& x, std::int64_t flatIndex) {
                torch::NoGradGuard noGrad;
                return x.reshape(-1)[flatIndex].item<double>();
            }

            // The four comparisons of isStable in Types.h, per element.
            [[nodiscard]] static Tensor stableElements(const Tensor& a1, const Tensor& a2) {
                torch::NoGradGuard noGrad;
                const Tensor onePlusA2 = 1.0 + a2;
                return (a2 > -1.0) & (a2 < 1.0) & (a1 < onePlusA2) & (a1 > -onePlusA2);
            }

            // "undefined", or "kDouble[8, 3] on cpu".
            [[nodiscard]] static std::string layout(const Tensor& x) {
                if (!x.defined())
                    return "undefined";
                std::ostringstream stream;
                stream << "k" << c10::toString(x.scalar_type()) << x.sizes() << " on " << x.device();
                return stream.str();
            }

            // A 0-d tensor by its value at max_digits10, anything else by its layout.
            [[nodiscard]] static std::string describe(const Tensor& x) {
                if (!x.defined() || x.dim() != 0)
                    return layout(x);
                std::ostringstream stream;
                stream << std::setprecision(std::numeric_limits<double>::max_digits10) << valueAt(x, 0);
                return stream.str();
            }
        };

        [[nodiscard]] inline bool isStable(const BiquadCoefficients<torch::Tensor>& coefficients) {
            using Ops = TensorOps<torch::Tensor>;
            if (!Ops::isFloatingPoint(coefficients.a1) || !Ops::isFloatingPoint(coefficients.a2))
                return false;
            return Ops::allTrue(Ops::stableElements(coefficients.a1, coefficients.a2));
        }

        [[nodiscard]] inline bool isStable(const SosParameters<torch::Tensor>& sos) {
            for (const BiquadCoefficients<torch::Tensor>& section : sos.sections) {
                if (!isStable(section))
                    return false;
            }
            return true;
        }

        inline std::ostream& operator<<(std::ostream& os, const BiquadCoefficients<torch::Tensor>& coefficients) {
            using Ops = TensorOps<torch::Tensor>;
            os << "b0=" << Ops::describe(coefficients.b0) << " b1=" << Ops::describe(coefficients.b1)
               << " b2=" << Ops::describe(coefficients.b2) << " a1=" << Ops::describe(coefficients.a1)
               << " a2=" << Ops::describe(coefficients.a2);
            return os;
        }

        // A design, which the designers compute in double, at the sample type T. At float each
        // coefficient is narrowed once, which is what butterworthLowPass<float> and the others do, so
        // the two agree bit for bit. At torch::Tensor each becomes a 0-d tensor made with options,
        // which sets the dtype, the device and requires_grad; at a floating T options is ignored.
        template <Sample T>
        [[nodiscard]] SosParameters<T> convertParameters(const SosParameters<double>& design,
                                                         const torch::TensorOptions& options = torch::kDouble) {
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
