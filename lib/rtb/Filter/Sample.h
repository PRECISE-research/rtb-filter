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

#ifndef rtb_Filter_Sample_h
#define rtb_Filter_Sample_h

#include <concepts>

namespace rtb {
    namespace filter {

        // Switched on for torch::Tensor by TensorSample.h and by nothing else. A variable template
        // rather than a macro, so that this concept and every class built on it read the same in
        // every translation unit, with torch or without.
        template <typename T>
        inline constexpr bool isTensorSample = false;

        // What Biquad and SosFilter run on. Include TensorSample.h before naming a tensor filter: a
        // compiler may cache a satisfaction check, so one made earlier keeps its old answer.
        template <typename T>
        concept Sample = std::floating_point<T> || isTensorSample<T>;

        // Declared only. TensorSample.h defines it, so a tensor branch that goes through it compiles
        // in a build without torch, where it is never instantiated.
        template <typename T>
        struct TensorOps;
    }// namespace filter
}// namespace rtb

#endif
