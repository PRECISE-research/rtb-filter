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

// One use of each renamed member with the deprecation diagnostic left ON:
// compatibilityShim.deprecatedMembersWarn fails unless the compiler names them.
// One call per line: MSVC reports at most one C4996 per source line.

#include "rtb/Filter/Designer.h"
#include "rtb/Filter/Polynomial.h"
#include "rtb/Filter/TransferFunction.h"

int main() {
    const rtb::filter::Polynomial<double> polynomial({ 1.0, 2.0 });
    // Built from coefficients: a designer would add a warning that is the other probe's subject.
    const rtb::filter::TransferFunction<> design(rtb::filter::Polynomial<double>({ 1.0, 2.0 }),
                                                 rtb::filter::Polynomial<double>({ 1.0, 0.5 }));

    const double evaluated{ polynomial.solveFor(0.0).real() };
    const double denominator{ design.a(0).real() };
    const double numerator{ design.b(0).real() };

    return (evaluated + denominator + numerator) > 0.0 ? 0 : 1;
}
