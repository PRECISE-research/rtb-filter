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

// The positive control for the compatibility shim: one use of the pre-1.0 namespace with the
// deprecation diagnostic left ON. compatibilityShim.oldSpellingWarns rebuilds this file and fails
// unless the compiler says the namespace is deprecated, so a shim that quietly stopped warning --
// an attribute dropped, the reopening moved in front of the definition -- is a red test rather than
// a silent loss of the migration message.
//
// A using-directive rather than a qualified type name on purpose: MSVC 19.44 and Clang 19.1.5
// diagnose both, but GCC 11.4 says nothing about a qualified type name. Do not suppress the warning
// here; suppressing it is what testCompatibilityShim.cpp does, and this file is the other half of
// the pair.

#include "rtb/Filter/Designer.h"
#include "rtb/Filter/TransferFunction.h"

using namespace rtb::Filter;

int main() {
    const TransferFunction<double> lowPass(butter2ndOrder<double>(6.0, 1000.0));
    return lowPass.getSamplingFrequency() > 0.0 ? 0 : 1;
}
