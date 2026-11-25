/* -------------------------------------------------------------------------- *
 * Copyright (c) 2010-2026 C. Pizzolato, M. Reggiani                          *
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

// zeroLagOffline's filter on a batch of 8 x 3 channels held in one torch::Tensor per sample, inside
// an autograd graph: the envelope a model trains through. Every element comes out exactly as
// SosFilter<double>::filtfilt gives that channel on its own, and the gradient at the first and the
// last sample of the record is finite and non-zero. That says the graph reaches both ends; it would
// say the same with detached seeds, whose gradient testTensor checks.
//
// Built only with FILTER_BUILD_TORCH_TESTS. TensorSample.h comes first here and after SosFilter.h in
// testTensor, so that both include orders are compiled.

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <numbers>
#include <vector>

#include <torch/torch.h>

#include "rtb/Filter/TensorSample.h"

#include "rtb/Filter/Designer.h"
#include "rtb/Filter/SosFilter.h"

int main() {
    using namespace rtb::filter;

    constexpr double rateHz = 2400.0;
    constexpr std::int64_t rows = 8;
    constexpr std::int64_t columns = 3;
    constexpr std::int64_t ticks = 1200;
    constexpr std::size_t channels = static_cast<std::size_t>(rows * columns);

    // Second order, 6 Hz, corrected for two passes: the envelope a muscle model is driven with.
    const SosParameters<double> design = butterworthZeroLagLowPass<double>(2, 6.0, rateHz);
    const SosFilter<double> reference(design);
    const SosFilter<torch::Tensor> zeroLag(convertParameters<torch::Tensor>(design));

    // Channel c is a 2 Hz movement whose amplitude and phase depend on c, under 40 Hz interference.
    std::vector<std::vector<double>> recorded(channels, std::vector<double>(static_cast<std::size_t>(ticks)));
    std::vector<double> timeMajor(channels * static_cast<std::size_t>(ticks));
    for (std::size_t c = 0; c < channels; ++c) {
        for (std::size_t n = 0; n < recorded[c].size(); ++n) {
            const double seconds = static_cast<double>(n) / rateHz;
            recorded[c][n] = (1.0 + 0.25 * static_cast<double>(c))
                                 * std::sin(2.0 * std::numbers::pi * 2.0 * seconds + 0.3 * static_cast<double>(c))
                             + 0.2 * std::sin(2.0 * std::numbers::pi * 40.0 * seconds + 1.1 * static_cast<double>(c));
            timeMajor[n * channels + c] = recorded[c][n];
        }
    }

    // One leaf holds the whole record; the filter takes it one [8, 3] sample at a time.
    const torch::Tensor record =
        torch::from_blob(timeMajor.data(), { ticks, rows, columns }, torch::kDouble).clone().requires_grad_(true);
    const torch::Tensor envelope = torch::stack(zeroLag.filtfilt(record.unbind(0)));

    const torch::Tensor values = envelope.detach().reshape({ ticks, rows * columns }).contiguous();
    const auto at = values.accessor<double, 2>();
    std::size_t mismatches{ 0 };
    for (std::size_t c = 0; c < channels; ++c) {
        const std::vector<double> want = reference.filtfilt(recorded[c]);
        for (std::size_t n = 0; n < want.size(); ++n) {
            const double got = at[static_cast<std::int64_t>(n)][static_cast<std::int64_t>(c)];
            if (std::memcmp(&got, &want[n], sizeof(double)) != 0)
                ++mismatches;
        }
    }

    // d(sum of the envelope)/d(record) at the first and the last sample of every channel: finite and
    // non-zero, which the two passes alone would make it.
    envelope.sum().backward();
    const torch::Tensor ends = torch::stack({ record.grad()[0], record.grad()[ticks - 1] });
    const bool endsAreLive = torch::isfinite(ends).all().item<bool>() && (ends != 0).all().item<bool>();

    std::cout << "filtfilt over " << channels << " channels of " << ticks << " samples: " << mismatches
              << " samples differ from SosFilter<double>::filtfilt\n"
              << "gradient at the first and last samples: between " << ends.min().item<double>() << " and "
              << ends.max().item<double>() << (endsAreLive ? ", finite and non-zero\n" : ", NOT all finite and non-zero\n");
    return (mismatches == 0 && endsAreLive) ? EXIT_SUCCESS : EXIT_FAILURE;
}
