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

// The version is written in four places that can drift apart -- three macros, the string literal
// beside them, the typed constants below them, and the number CMake read back out of the header --
// and nothing but this file compares them. The last of those is the one that matters in practice:
// find_package(Filter 1.0) is answered from the CMake number, #if RTB_FILTER_VERSION from the
// macro, and a consumer that met two different answers would have no way to tell which was right.
//
// None of these is written as a static_assert. A static_assert turns a drift into a compile error,
// which stops the build that would have reported it and leaves the suite with nothing to run and
// nothing to print; as a case it fails, prints both values, and the rest of the suite still runs.

#include <cstring>
#include <iostream>
#include <string>
#include <string_view>

#include "rtb/Filter/Version.h"
#include "support/Check.h"

using namespace rtb::test;

// Set on this test target only, from PROJECT_VERSION and its components. Failing the build here
// rather than defaulting them keeps a mis-spelled definition from turning into a case that compares
// the header against itself and passes.
#if !defined(FILTER_TEST_PROJECT_VERSION) || !defined(FILTER_TEST_PROJECT_VERSION_MAJOR) \
    || !defined(FILTER_TEST_PROJECT_VERSION_MINOR) || !defined(FILTER_TEST_PROJECT_VERSION_PATCH)
    #error "testVersion needs FILTER_TEST_PROJECT_VERSION and its three components from CMake"
#endif

namespace {

    [[nodiscard]] std::string spellOut(int major, int minor, int patch) {
        return std::to_string(major) + "." + std::to_string(minor) + "." + std::to_string(patch);
    }

    int runMacrosAgreeWithTheConstants() {
        bool failed{ false };
        failed |= check(rtb::filter::versionMajor == RTB_FILTER_VERSION_MAJOR,
                        "versionMajor is RTB_FILTER_VERSION_MAJOR = "
                            + std::to_string(RTB_FILTER_VERSION_MAJOR));
        failed |= check(rtb::filter::versionMinor == RTB_FILTER_VERSION_MINOR,
                        "versionMinor is RTB_FILTER_VERSION_MINOR = "
                            + std::to_string(RTB_FILTER_VERSION_MINOR));
        failed |= check(rtb::filter::versionPatch == RTB_FILTER_VERSION_PATCH,
                        "versionPatch is RTB_FILTER_VERSION_PATCH = "
                            + std::to_string(RTB_FILTER_VERSION_PATCH));
        failed |= check(rtb::filter::versionString == std::string_view(RTB_FILTER_VERSION_STRING),
                        "versionString is RTB_FILTER_VERSION_STRING = \"" RTB_FILTER_VERSION_STRING "\"");
        return failed ? 1 : 0;
    }

    int runCombinedVersionEncodesTheComponents() {
        bool failed{ false };
        const int combined{ RTB_FILTER_VERSION };
        const int expected{ RTB_FILTER_VERSION_MAJOR * 10000 + RTB_FILTER_VERSION_MINOR * 100
                            + RTB_FILTER_VERSION_PATCH };
        failed |= check(combined == expected,
                        "RTB_FILTER_VERSION is " + std::to_string(expected) + ", got "
                            + std::to_string(combined));

        // The encoding is only worth having if it orders releases, and it orders them only while
        // minor and patch stay inside their two digits. Both halves would pass with the macro
        // written major * 100 + minor + patch, which is why the budget is asserted as well.
        failed |= check(RTB_FILTER_VERSION_MINOR < 100 && RTB_FILTER_VERSION_PATCH < 100,
                        "minor and patch fit the two decimal digits the encoding gives them");
        failed |= check(combined >= 10000, "1.0.0 encodes as 10000 or more, got " + std::to_string(combined));
        return failed ? 1 : 0;
    }

    int runVersionStringSpellsTheComponents() {
        bool failed{ false };
        const std::string fromComponents(
            spellOut(RTB_FILTER_VERSION_MAJOR, RTB_FILTER_VERSION_MINOR, RTB_FILTER_VERSION_PATCH));
        const std::string literal(RTB_FILTER_VERSION_STRING);
        failed |= check(literal == fromComponents,
                        "RTB_FILTER_VERSION_STRING \"" + literal + "\" spells the three numbers as \""
                            + fromComponents + "\"");
        return failed ? 1 : 0;
    }

    int runProjectVersionMatchesTheHeader() {
        bool failed{ false };
        const std::string fromCMake(FILTER_TEST_PROJECT_VERSION);
        failed |= check(fromCMake == std::string(RTB_FILTER_VERSION_STRING),
                        "PROJECT_VERSION \"" + fromCMake + "\" is the header's \""
                            RTB_FILTER_VERSION_STRING "\"");

        // Component by component as well as as a string, because project() normalises what it is
        // given: a header saying 1.0 rather than 1.0.0 would leave PROJECT_VERSION_PATCH empty
        // while the strings still looked close enough to read past.
        failed |= check(FILTER_TEST_PROJECT_VERSION_MAJOR == RTB_FILTER_VERSION_MAJOR,
                        "PROJECT_VERSION_MAJOR is " + std::to_string(RTB_FILTER_VERSION_MAJOR));
        failed |= check(FILTER_TEST_PROJECT_VERSION_MINOR == RTB_FILTER_VERSION_MINOR,
                        "PROJECT_VERSION_MINOR is " + std::to_string(RTB_FILTER_VERSION_MINOR));
        failed |= check(FILTER_TEST_PROJECT_VERSION_PATCH == RTB_FILTER_VERSION_PATCH,
                        "PROJECT_VERSION_PATCH is " + std::to_string(RTB_FILTER_VERSION_PATCH));
        return failed ? 1 : 0;
    }

    struct Case {
        const char* name;
        int (*run)();
    };

    constexpr Case cases[]{
        { "macrosAgreeWithTheConstants", &runMacrosAgreeWithTheConstants },
        { "combinedVersionEncodesTheComponents", &runCombinedVersionEncodesTheComponents },
        { "versionStringSpellsTheComponents", &runVersionStringSpellsTheComponents },
        { "projectVersionMatchesTheHeader", &runProjectVersionMatchesTheHeader },
    };

    int usage(const char* program) {
        std::cerr << "usage: " << program << " <case>\ncases:\n";
        for (const Case& c : cases)
            std::cerr << "    " << c.name << "\n";
        return 2;
    }
}// namespace

int main(int argc, char* argv[]) {
    if (argc != 2)
        return usage(argv[0]);
    for (const Case& c : cases) {
        if (std::strcmp(argv[1], c.name) == 0)
            return c.run();
    }
    std::cerr << "unknown case: " << argv[1] << "\n";
    return usage(argv[0]);
}
