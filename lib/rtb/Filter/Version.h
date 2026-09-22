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

#ifndef rtb_Filter_Version_h
#define rtb_Filter_Version_h

#include <string_view>

// THE VERSION LIVES HERE, and the root CMakeLists.txt reads it back with file(STRINGS) to set
// project(Filter VERSION ...). The direction matters: the headers are the part of this library that
// gets vendored -- one surveyed consumer carries a copy of the include directory with no CMake at
// all -- so a version held in the build system would be left behind by exactly the copies that most
// need to say what they are. Nothing generates this file; editing the three numbers below is how a
// release is cut, and version.projectVersionMatchesTheHeader fails if CMake and the header disagree.
//
// Macros as well as constants, because the two answer different questions. A consumer that has to
// compile against more than one release needs #if RTB_FILTER_VERSION >= 10100, which only the
// preprocessor can decide; a consumer that logs or prints its dependency versions wants a typed
// value it can pass around without a macro leaking into its own namespace.
#define RTB_FILTER_VERSION_MAJOR 1
#define RTB_FILTER_VERSION_MINOR 0
#define RTB_FILTER_VERSION_PATCH 0

// One comparable integer: major * 10000 + minor * 100 + patch. It orders releases correctly as long
// as minor and patch stay below 100, which is the same budget the usual 1000000/1000/1 encodings
// give; this one is the one a person can read back at a glance (10000 is 1.0.0, 10203 is 1.2.3).
#define RTB_FILTER_VERSION \
    (RTB_FILTER_VERSION_MAJOR * 10000 + RTB_FILTER_VERSION_MINOR * 100 + RTB_FILTER_VERSION_PATCH)

// Spelled out rather than assembled from the three numbers with a stringising macro, so that a grep,
// a package manager's recipe or CMake's file(STRINGS) finds the whole version written down in one
// place. version.versionStringSpellsTheComponents is what keeps it in step with them.
#define RTB_FILTER_VERSION_STRING "1.0.0"

namespace rtb {
    namespace filter {

        // No rtb::Filter re-export at the foot of this header, unlike the five that carry one --
        // Designer.h, DirectFormFilter.h, Polynomial.h, StateSpaceFilter.h and TransferFunction.h:
        // these names are new in 1.0, so there is no pre-1.0 spelling of them to keep compiling.
        inline constexpr int versionMajor{ RTB_FILTER_VERSION_MAJOR };
        inline constexpr int versionMinor{ RTB_FILTER_VERSION_MINOR };
        inline constexpr int versionPatch{ RTB_FILTER_VERSION_PATCH };

        // A view of the string literal above, which has static storage duration, so this is safe to
        // return, store and outlive any scope.
        inline constexpr std::string_view versionString{ RTB_FILTER_VERSION_STRING };
    }// namespace filter
}// namespace rtb

#endif
