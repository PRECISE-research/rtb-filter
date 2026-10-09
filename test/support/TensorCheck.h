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

#ifndef TensorCheck_h
#define TensorCheck_h

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <iostream>
#include <limits>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include <torch/torch.h>

#include "Check.h"

namespace rtb {
    namespace test {

        // Bit equality, element by element. memcmp rather than ==, so that a -0 against a +0 and one
        // NaN against another count as mismatches; worst is |got - want| over the mismatches, NaN
        // once a NaN was among them.
        struct BitComparison {
            std::size_t compared{ 0 };
            std::size_t mismatches{ 0 };
            double worst{ 0.0 };
        };

        template <typename Scalar>
        void compareBits(BitComparison& comparison, Scalar got, Scalar want) {
            ++comparison.compared;
            if (std::memcmp(&got, &want, sizeof(Scalar)) == 0)
                return;
            ++comparison.mismatches;
            const double difference = std::abs(static_cast<double>(got) - static_cast<double>(want));
            // Written so that a NaN difference replaces the worst and is never replaced.
            if (!(difference <= comparison.worst))
                comparison.worst = difference;
        }

        // A tensor's elements in row-major order.
        template <typename Scalar>
        [[nodiscard]] std::vector<Scalar> elementsOf(const torch::Tensor& x) {
            const torch::Tensor flat = x.detach().contiguous().reshape(-1);
            std::vector<Scalar> values(static_cast<std::size_t>(flat.numel()));
            std::memcpy(values.data(), flat.data_ptr<Scalar>(), values.size() * sizeof(Scalar));
            return values;
        }

        template <typename Scalar>
        void compareBits(BitComparison& comparison, const torch::Tensor& got, const std::vector<Scalar>& want) {
            const std::vector<Scalar> values(elementsOf<Scalar>(got));
            if (values.size() != want.size()) {
                comparison.compared += want.size();
                comparison.mismatches += want.size();
                comparison.worst = std::numeric_limits<double>::quiet_NaN();
                return;
            }
            for (std::size_t i = 0; i < values.size(); ++i)
                compareBits(comparison, values[i], want[i]);
        }

        inline bool checkBitEqual(const BitComparison& comparison, const std::string& what) {
            // Nothing compared is a vacuous pass, and so a failure.
            const bool passed = comparison.compared > 0 && comparison.mismatches == 0;
            std::cout << "\t" << what << (passed ? " (PASS)" : " (FAIL)") << " mismatches="
                      << comparison.mismatches << " of " << comparison.compared
                      << " worst |difference|=" << atFullPrecision(comparison.worst) << std::endl;
            return !passed;
        }

        // A tensor of the given shape holding values in row-major order, copied exactly.
        template <typename Scalar>
        [[nodiscard]] torch::Tensor tensorOf(std::vector<Scalar> values, const std::vector<std::int64_t>& shape) {
            const torch::Dtype dtype = std::is_same_v<Scalar, float> ? torch::kFloat : torch::kDouble;
            return torch::from_blob(values.data(), shape, dtype).clone();
        }

        // streams[e] is element e's stream. Tick n of the series is a tensor of the given shape whose
        // element e, in row-major order, is streams[e][n]: time-major, as the filters take a series.
        template <typename Scalar>
        [[nodiscard]] std::vector<torch::Tensor> seriesOf(const std::vector<std::vector<Scalar>>& streams,
                                                          const std::vector<std::int64_t>& shape) {
            std::vector<torch::Tensor> series;
            const std::size_t length = streams.front().size();
            series.reserve(length);
            for (std::size_t n = 0; n < length; ++n) {
                std::vector<Scalar> tick(streams.size());
                for (std::size_t e = 0; e < streams.size(); ++e)
                    tick[e] = streams[e][n];
                series.push_back(tensorOf(std::move(tick), shape));
            }
            return series;
        }
    }// namespace test
}// namespace rtb

#endif
