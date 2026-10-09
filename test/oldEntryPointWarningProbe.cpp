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

// The positive control for the five deprecated ENTRY POINTS, as renamedMemberWarningProbe.cpp is
// for the three renamed members and shimWarningProbe.cpp for the namespace itself.
//
// These five are the ones whose messages carry the migration: rtb::Filter::butter says that the new
// spelling returns a DIFFERENT filter and points at doc/migration.md, and StateSpaceFilter::pass
// says that it assumed a 1 ms step. Every translation unit in the suite that calls them switches
// the diagnostic off first -- testCompatibilityShim.cpp, testLegacyBehaviour.cpp,
// testInstantiation.cpp, testStateSpaceFilter.cpp and testRealTimeSafety.cpp all have to, to stay
// warning-clean -- so without this file nothing asserts that a caller ever sees them.
//
// One call per line: MSVC reports at most one C4996 per source line, so two calls on one line would
// let an attribute go missing unnoticed. compatibilityShim.oldEntryPointsWarn names a phrase from
// each of the five messages, and runShimWarningProbe.cmake fails on the first one that no
// diagnostic carries.

#include <vector>

#include "rtb/Filter/Designer.h"
#include "rtb/Filter/StateSpaceFilter.h"
#include "rtb/Filter/TransferFunction.h"

int main() {
    const rtb::filter::TransferFunction<double> cascade(rtb::Filter::butter<double>(4, 6.0, 1000.0));
    const rtb::filter::TransferFunction<double> second(rtb::Filter::butter2ndOrder<double>(6.0, 1000.0));
    // The one-argument overload takes an ALREADY pre-warped tan(pi*fc/fs), which is what
    // 0.018870 is for 6 Hz at 1000 Hz.
    const rtb::filter::TransferFunction<double> prewarped(rtb::Filter::butter2ndOrder<double>(0.018870));

    rtb::filter::StateSpaceFilter<double> stateSpace;
    const double filtered{ stateSpace.filter(1.0, 0.0, 6.0) };
    const std::vector<double> passed(stateSpace.pass(std::vector<double>{ 1.0, 1.0, 1.0 }, 6.0));

    return (cascade.getSamplingFrequency() > 0.0 && second.getSamplingFrequency() > 0.0
            && prewarped.getSamplingFrequency() >= 0.0 && filtered == 1.0 && passed.size() == 3)
             ? 0
             : 1;
}
