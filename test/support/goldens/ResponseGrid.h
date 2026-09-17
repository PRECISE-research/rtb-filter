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


// GENERATED FILE -- DO NOT EDIT BY HAND.
//
// Written by tools/generateGoldens.py from tools/goldens/responseGrid.py. To change it, change that
// module and rerun
//
//     python tools/generateGoldens.py
//
// then commit the result. Every number below is scipy or numpy output, or the analytic replica the
// module documents; none of it is this library's own output, because a golden taken from the code
// under test asserts only that the code has not changed, not that it is right.
//
// There is deliberately no date and no library version in this file. Either would make a
// regeneration differ from the committed copy even when every number is identical, and the
// freshness check is exactly "rerun the generator and see git diff stay empty". The versions this
// was last generated with are in tools/README.md.
//
// The frequency grid the response goldens are sampled on, and the -3 dB level.

#ifndef goldens_ResponseGrid_h
#define goldens_ResponseGrid_h

#include <cstddef>

namespace goldens {
    // Normalised to the sample rate: a design at sampleRateHz is evaluated at
    // responseGridNormalised[i] * sampleRateHz, which is exactly how the generator evaluated
    // it, so the product is the same double on both sides.
    // Log-spaced from 1e-4 to just under 0.5, so the grid never lands on Nyquist.
    inline constexpr std::size_t responseGridPointCount = 32;

    inline constexpr double responseGridNormalised[]{
        0.0001, 0.00013161906789244208, 0.00017323579032875276, 0.00022801133248680967,
        0.00030010639050827585, 0.00039499723387264495, 0.00051989167742410474, 0.00068427657987598831,
        0.00090063845623905765, 0.0011854119411827263, 0.0015602281476704096, 0.0020535577449593057,
        0.0027028735625484936, 0.0035574969893375657, 0.0046823443776677978, 0.006162858025400517,
        0.0081114962885667306, 0.010676275807141552, 0.014052014702986008, 0.018495130772179093,
        0.024343118727830348, 0.032040185965520808, 0.042170994118823524, 0.055505069380172092,
        0.073055254951235785, 0.096154645613263673, 0.12655784829145858, 0.16657426026594871,
        0.21924348871077218, 0.28856623625598982, 0.37980819041243602, 0.49990000000000001,
    };

    // 20*log10(1/sqrt(2)), the level every -3 dB statement in the suite is measured against.
    // Spelled out here once so that no test carries its own rounded copy of it.
    inline constexpr double minusThreeDecibels = -3.0102999566398125;
}// namespace goldens

#endif
