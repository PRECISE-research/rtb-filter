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

// The positive control for the renamed members, the other half of the pair with
// testCompatibilityShim's deprecatedMembersStillForward: that case proves the old members still
// give the same numbers, and it silences the diagnostic to do so, so on its own it would pass just
// as well with every [[deprecated]] deleted. compatibilityShim.deprecatedMembersWarn rebuilds this
// file and fails unless the compiler names them.
//
// One call per line: MSVC reports at most one C4996 per source line, so three calls on one line
// would let two of the three attributes go missing unnoticed.
//
// Unlike the namespace attribute, all three compilers diagnose a deprecated member -- measured on
// MSVC 19.44, clang-cl 19.1.5 and GCC 11.4 -- so this test is registered everywhere.

#include "rtb/Filter/Designer.h"
#include "rtb/Filter/Polynomial.h"
#include "rtb/Filter/TransferFunction.h"

int main() {
    const rtb::filter::Polynomial<double> polynomial({ 1.0, 2.0 });
    // Built from coefficients rather than from a designer: every pre-1.0 designer spelling is
    // deprecated now, and a second warning here would be the other probe's subject, not this one's.
    const rtb::filter::TransferFunction<> design(rtb::filter::Polynomial<double>({ 1.0, 2.0 }),
                                                 rtb::filter::Polynomial<double>({ 1.0, 0.5 }));

    const double evaluated{ polynomial.solveFor(0.0).real() };
    const double denominator{ design.a(0).real() };
    const double numerator{ design.b(0).real() };

    return (evaluated + denominator + numerator) > 0.0 ? 0 : 1;
}
