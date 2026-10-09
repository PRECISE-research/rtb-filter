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

// THE VERSION LIVES HERE, and the root CMakeLists.txt reads it back with file(STRINGS): the headers
// are the part of this library that gets vendored, so a version held in the build system would be
// left behind by exactly the copies that most need to say what they are. Editing the three numbers
// below is how a release is cut. Macros as well as constants, because only the preprocessor can
// decide #if RTB_FILTER_VERSION >= 10100.
#define RTB_FILTER_VERSION_MAJOR 1
#define RTB_FILTER_VERSION_MINOR 0
#define RTB_FILTER_VERSION_PATCH 0

// One comparable integer: major * 10000 + minor * 100 + patch, which orders releases correctly as
// long as minor and patch stay below 100 and reads back at a glance (10203 is 1.2.3).
#define RTB_FILTER_VERSION \
    (RTB_FILTER_VERSION_MAJOR * 10000 + RTB_FILTER_VERSION_MINOR * 100 + RTB_FILTER_VERSION_PATCH)

// Spelled out rather than assembled with a stringising macro, so that a grep, a package manager's
// recipe or CMake's file(STRINGS) finds the whole version written down in one place.
#define RTB_FILTER_VERSION_STRING "1.0.0"

namespace rtb {
    namespace filter {

        // No rtb::Filter re-export at the foot of this header: these names are new in 1.0.
        inline constexpr int versionMajor{ RTB_FILTER_VERSION_MAJOR };
        inline constexpr int versionMinor{ RTB_FILTER_VERSION_MINOR };
        inline constexpr int versionPatch{ RTB_FILTER_VERSION_PATCH };

        // A view of the string literal above, which has static storage duration.
        inline constexpr std::string_view versionString{ RTB_FILTER_VERSION_STRING };
    }// namespace filter
}// namespace rtb

#endif
