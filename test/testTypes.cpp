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

#include <cstddef>
#include <cstring>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

#include "rtb/Filter/Types.h"
#include "support/Check.h"
#include "support/goldens/Designer.h"

using namespace rtb::filter;
using namespace rtb::test;

namespace {

    [[nodiscard]] bool contains(const std::string& text, const std::string& phrase) {
        return text.find(phrase) != std::string::npos;
    }

    // Six doubles per section, as scipy lays them out: b0, b1, b2, a0, a1, a2.
    [[nodiscard]] BiquadCoefficients<double> sectionFromGolden(const double* sections, std::size_t index) {
        const double* row = sections + 6 * index;
        return BiquadCoefficients<double>{ row[0], row[1], row[2], row[4], row[5] };
    }

    [[nodiscard]] SosParameters<double> designFromGolden(const goldens::SosDesign& design) {
        SosParameters<double> sos;
        sos.sampleRateHz = design.sampleRateHz;
        for (std::size_t k = 0; k < design.sectionCount; ++k)
            sos.sections.push_back(sectionFromGolden(design.sections, k));
        return sos;
    }

    int runGoldenDesignsAreStable() {
        bool failed{ false };
        std::size_t sectionsChecked{ 0 };
        std::size_t unstableSections{ 0 };
        std::size_t unstableDesigns{ 0 };
        std::size_t wrongLeadingDenominator{ 0 };
        std::string firstUnstable;

        for (std::size_t d = 0; d < goldens::sosDesignCount; ++d) {
            const goldens::SosDesign& design = goldens::sosDesigns[d];
            for (std::size_t k = 0; k < design.sectionCount; ++k) {
                ++sectionsChecked;
                if (design.sections[6 * k + 3] != 1.0)
                    ++wrongLeadingDenominator;
                if (!isStable(sectionFromGolden(design.sections, k))) {
                    ++unstableSections;
                    if (firstUnstable.empty())
                        firstUnstable = std::string(design.name) + " section " + std::to_string(k);
                }
            }
            if (!isStable(designFromGolden(design)))
                ++unstableDesigns;
        }

        std::cout << "\tchecked " << sectionsChecked << " sections across " << goldens::sosDesignCount
                  << " scipy designs" << std::endl;
        failed |= check(sectionsChecked == 600,
                        "the golden set carries 600 sections, measured " + std::to_string(sectionsChecked));
        failed |= check(wrongLeadingDenominator == 0,
                        "every golden section has a0 = 1, so five coefficients are the whole section, "
                        "sections with a0 != 1 measured " + std::to_string(wrongLeadingDenominator));
        failed |= check(unstableSections == 0,
                        "every section of every scipy design passes the Jury test, first failure: "
                            + (firstUnstable.empty() ? std::string("none") : firstUnstable));
        failed |= check(unstableDesigns == 0, "and so does every design taken whole");
        return failed ? 1 : 0;
    }

    struct StabilityCase {
        const char* name;
        double a1;
        double a2;
        double largestPoleMagnitude;   // numpy.roots([1, a1, a2]), printed to 15 digits
        bool stable;
    };

    // Exactly on a boundary max|z| is 1: an oscillation that never decays is not stable.
    constexpr StabilityCase stabilityCases[]{
        { "a2 on the upper edge", 0.0, 1.0, 1.000000000000000, false },
        { "a2 just inside the upper edge", 0.0, 0.999999, 0.999999499999875, true },
        { "a2 just outside the upper edge", 0.0, 1.000001, 1.000000499999875, false },
        { "a2 on the lower edge", 0.0, -1.0, 1.000000000000000, false },
        { "a2 just inside the lower edge", 0.0, -0.999999, 0.999999499999875, true },
        { "a2 just outside the lower edge", 0.0, -1.000001, 1.000000499999875, false },
        { "a1 on the upper edge 1 + a2", 1.5, 0.5, 1.000000000000000, false },
        { "a1 just inside the upper edge", 1.499999, 0.5, 0.999997999996000, true },
        { "a1 just outside the upper edge", 1.500001, 0.5, 1.000001999996000, false },
        { "a1 on the lower edge -(1 + a2)", -1.5, 0.5, 1.000000000000000, false },
        { "a1 just inside the lower edge", -1.499999, 0.5, 0.999997999996000, true },
        { "a1 just outside the lower edge", -1.500001, 0.5, 1.000001999996000, false },
        { "first order on the upper edge", 1.0, 0.0, 1.000000000000000, false },
        { "first order just inside the upper edge", 0.999999, 0.0, 0.999999000000000, true },
        { "first order just outside the upper edge", 1.000001, 0.0, 1.000001000000000, false },
        { "first order on the lower edge", -1.0, 0.0, 1.000000000000000, false },
        { "first order just inside the lower edge", -0.999999, 0.0, 0.999999000000000, true },
        { "first order just outside the lower edge", -1.000001, 0.0, 1.000001000000000, false },
    };

    int runDetectsUnstableSections() {
        bool failed{ false };
        for (const StabilityCase& c : stabilityCases) {
            const BiquadCoefficients<double> section{ 1.0, 0.0, (c.a2 == 0.0) ? 0.0 : 1.0, c.a1, c.a2 };
            const bool got = isStable(section);
            std::cout << "\t" << c.name << ": a1=" << atFullPrecision(c.a1) << " a2=" << atFullPrecision(c.a2)
                      << " numpy max|z|=" << atFullPrecision(c.largestPoleMagnitude) << std::endl;
            failed |= check(got == c.stable,
                            std::string(c.name) + " is judged " + (c.stable ? "stable" : "unstable"));
            failed |= check((c.largestPoleMagnitude < 1.0) == c.stable,
                            "and numpy's largest pole magnitude says the same thing");
        }

        SosParameters<double> mixed;
        mixed.sampleRateHz = 1000.0;
        mixed.sections.push_back(BiquadCoefficients<double>{ 1.0, 0.0, 0.0, -0.5, 0.2 });
        mixed.sections.push_back(BiquadCoefficients<double>{ 1.0, 0.0, 1.0, 0.0, 1.5 });
        mixed.sections.push_back(BiquadCoefficients<double>{ 1.0, 0.0, 0.0, -0.9, 0.1 });
        failed |= check(!isStable(mixed), "a cascade with one unstable section in the middle is unstable");
        mixed.sections[1].a2 = 0.5;
        failed |= check(isStable(mixed), "and is stable once that section is brought inside the circle");

        // Four comparisons rather than two std::abs, so that a NaN cannot come back stable.
        const double notANumber = std::numeric_limits<double>::quiet_NaN();
        failed |= check(!isStable(BiquadCoefficients<double>{ 1.0, 0.0, 1.0, notANumber, 0.5 }),
                        "a NaN in a1 is not stable");
        failed |= check(!isStable(BiquadCoefficients<double>{ 1.0, 0.0, 1.0, 0.5, notANumber }),
                        "and neither is a NaN in a2");
        return failed ? 1 : 0;
    }

    int runFirstOrderSections() {
        bool failed{ false };
        // With b2 == a2 == 0 the Jury condition collapses to |a1| < 1.
        const goldens::SosDesign& firstOrder = goldens::sosDesigns[0];
        failed |= check(std::strcmp(firstOrder.name, "lowPass order 1, 0.5 Hz at 1000 Hz") == 0,
                        "golden design 0 is the order-1 low-pass this case is about");
        failed |= check(firstOrder.sectionCount == 1, "and it is a single section");
        const BiquadCoefficients<double> section(sectionFromGolden(firstOrder.sections, 0));
        failed |= checkClose(section.b2, 0.0, 0.0, "whose b2 is exactly zero");
        failed |= checkClose(section.a2, 0.0, 0.0, "and whose a2 is exactly zero");
        failed |= check(isStable(section), "and which is stable");

        const BiquadCoefficients<double> identity;
        failed |= check(isStable(identity), "a default-constructed section is stable");
        failed |= checkClose(identity.b0, 1.0, 0.0, "because it is the identity: b0 = 1");
        failed |= checkClose(identity.b1, 0.0, 0.0, "with b1 = 0");
        failed |= checkClose(identity.a1, 0.0, 0.0, "and a1 = 0");

        failed |= check(isStable(BiquadCoefficients<float>{ 1.0f, 0.0f, 0.0f, 0.999999f, 0.0f }),
                        "float: a first-order pole at 0.999999 is stable");
        failed |= check(!isStable(BiquadCoefficients<float>{ 1.0f, 0.0f, 0.0f, 1.0f, 0.0f }),
                        "float: a first-order pole on the unit circle is not");

        const SosParameters<double> empty;
        failed |= check(isStable(empty),
                        "an empty cascade is vacuously stable; rejecting it is SosFilter's job, not this one's");
        return failed ? 1 : 0;
    }

    int runStreamsBothTypes() {
        bool failed{ false };
        // A free operator<< is only compiled where it is called, and this is the only call.
        const BiquadCoefficients<double> section{ 0.25, 0.5, 0.25, -0.5, 0.125 };
        std::ostringstream sectionStream;
        sectionStream << section;
        const std::string sectionText(sectionStream.str());
        std::cout << "\tBiquadCoefficients<double>: " << sectionText << std::endl;
        failed |= check(contains(sectionText, "b0=0.25"), "the section stream names b0 and its value");
        failed |= check(contains(sectionText, "b1=0.5"), "and b1");
        failed |= check(contains(sectionText, "b2=0.25"), "and b2");
        failed |= check(contains(sectionText, "a1=-0.5"), "and a1");
        failed |= check(contains(sectionText, "a2=0.125"), "and a2");

        SosParameters<double> sos;
        sos.sampleRateHz = 1000.0;
        sos.sections.push_back(section);
        sos.sections.push_back(BiquadCoefficients<double>{ 1.0, 0.0, 0.0, -0.75, 0.0 });
        std::ostringstream sosStream;
        sosStream << sos;
        const std::string sosText(sosStream.str());
        std::cout << "\tSosParameters<double>: " << sosText << std::endl;
        failed |= check(contains(sosText, "sampleRateHz=1000"), "the cascade stream names its sample rate");
        failed |= check(contains(sosText, "sections=2"), "and how many sections it holds");
        failed |= check(contains(sosText, "[0] b0=0.25"), "and indexes the first section");
        failed |= check(contains(sosText, "[1] b0=1"), "and the second");

        SosParameters<float> floatSos;
        floatSos.sampleRateHz = 2000.0;
        floatSos.sections.push_back(BiquadCoefficients<float>{ 0.5f, 0.5f, 0.0f, -0.25f, 0.0f });
        std::ostringstream floatStream;
        floatStream << floatSos.sections[0] << " | " << floatSos;
        const std::string floatText(floatStream.str());
        failed |= check(contains(floatText, "b0=0.5"), "the float section streams too");
        failed |= check(contains(floatText, "sampleRateHz=2000"), "and so does the float cascade");

        std::ostringstream emptyStream;
        emptyStream << SosParameters<double>{};
        failed |= check(contains(emptyStream.str(), "sections=0"),
                        "an empty cascade streams without touching a section");
        return failed ? 1 : 0;
    }

    struct Case {
        const char* name;
        int (*run)();
    };

    constexpr Case cases[]{
        { "goldenDesignsAreStable", &runGoldenDesignsAreStable },
        { "detectsUnstableSections", &runDetectsUnstableSections },
        { "firstOrderSections", &runFirstOrderSections },
        { "streamsBothTypes", &runStreamsBothTypes },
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
