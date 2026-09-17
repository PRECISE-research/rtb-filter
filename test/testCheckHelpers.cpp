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

// The helpers every other suite reports through, so they get a suite of their own. Most of these
// cases exercise the FAILURE path: the case passes when the helper correctly reports a failure, and
// the helper's own "(FAIL)" line is captured rather than printed, so that a green log stays readable
// and so that the printed text itself can be asserted on.

#include <cstring>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>

#include "support/Check.h"

using namespace rtb::test;

namespace {

    // Redirects std::cout for as long as it is alive. The helpers print unconditionally, which is
    // the point of them, so a case that drives one into failing has to take the output somewhere.
    class CaptureCout {
    public:
        CaptureCout() : buffer_(), previous_(std::cout.rdbuf(buffer_.rdbuf())) {}
        CaptureCout(const CaptureCout&) = delete;
        CaptureCout& operator=(const CaptureCout&) = delete;
        ~CaptureCout() { std::cout.rdbuf(previous_); }
        [[nodiscard]] std::string getText() const { return buffer_.str(); }

    private:
        std::ostringstream buffer_;
        std::streambuf* previous_;
    };

    struct Outcome {
        bool failed{ false };
        std::string text;
    };

    template <typename F>
    Outcome runCaptured(F&& f) {
        CaptureCout capture;
        Outcome outcome;
        outcome.failed = f();
        outcome.text = capture.getText();
        return outcome;
    }

    [[nodiscard]] bool contains(const std::string& text, const std::string& phrase) {
        return text.find(phrase) != std::string::npos;
    }

    int runCheckReportsATrueCondition() {
        bool failed{ false };
        const Outcome outcome = runCaptured([] { return check(true, "a true condition"); });
        failed |= check(!outcome.failed, "check returns false, its no-failure value, for a true condition");
        failed |= check(contains(outcome.text, "(PASS)"), "check prints (PASS) for a true condition");
        failed |= check(contains(outcome.text, "\ta true condition"), "check prints a tab and the description");
        return failed ? 1 : 0;
    }

    int runCheckReportsAFalseCondition() {
        bool failed{ false };
        const Outcome outcome = runCaptured([] { return check(false, "a false condition"); });
        failed |= check(outcome.failed, "check returns true, its failure value, for a false condition");
        failed |= check(contains(outcome.text, "(FAIL)"), "check prints (FAIL) for a false condition");
        return failed ? 1 : 0;
    }

    int runCheckCloseAcceptsWithinTolerance() {
        bool failed{ false };
        const Outcome outcome = runCaptured([] { return checkClose(1.0 + 5e-13, 1.0, 1e-12, "inside"); });
        failed |= check(!outcome.failed, "checkClose accepts an error of 5e-13 against a tolerance of 1e-12");
        failed |= check(contains(outcome.text, "(PASS)"), "checkClose prints (PASS) when it accepts");
        // An error exactly on the tolerance is accepted: the comparison is <=, and a test that asks
        // for 1e-12 should not fail on an error of exactly 1e-12.
        const Outcome onTheBoundary = runCaptured([] { return checkClose(2.0, 1.0, 1.0, "on the boundary"); });
        failed |= check(!onTheBoundary.failed, "checkClose accepts an error exactly equal to the tolerance");
        return failed ? 1 : 0;
    }

    int runCheckCloseRejectsOutsideTolerance() {
        bool failed{ false };
        const Outcome outcome = runCaptured([] { return checkClose(1.0 + 2e-12, 1.0, 1e-12, "outside"); });
        failed |= check(outcome.failed, "checkClose rejects an error of 2e-12 against a tolerance of 1e-12");
        failed |= check(contains(outcome.text, "(FAIL)"), "checkClose prints (FAIL) when it rejects");
        failed |= check(contains(outcome.text, "|error|="), "checkClose prints the absolute error");
        failed |= check(contains(outcome.text, "tolerance="), "checkClose prints the tolerance it was given");
        return failed ? 1 : 0;
    }

    int runCheckCloseRejectsNotANumber() {
        bool failed{ false };
        const double notANumber = std::numeric_limits<double>::quiet_NaN();
        const Outcome fromGot = runCaptured([notANumber] { return checkClose(notANumber, 1.0, 1e-12, "nan got"); });
        failed |= check(fromGot.failed, "checkClose rejects a NaN measurement instead of passing vacuously");
        const Outcome fromWant = runCaptured([notANumber] { return checkClose(1.0, notANumber, 1e-12, "nan want"); });
        failed |= check(fromWant.failed, "checkClose rejects a NaN expectation");
        const Outcome fromRel = runCaptured([notANumber] { return checkCloseRel(notANumber, 1.0, 1e-9, "nan rel"); });
        failed |= check(fromRel.failed, "checkCloseRel rejects a NaN measurement");
        return failed ? 1 : 0;
    }

    int runCheckClosePrintsSeventeenDigits() {
        bool failed{ false };
        // 0.1 + 0.2 is one ulp above 0.3. The whole reason the helpers print at max_digits10 is that
        // a move this size has to be visible when two test logs are diffed, so assert the digits.
        const double oneUlpAbove = 0.1 + 0.2;
        const Outcome outcome =
            runCaptured([oneUlpAbove] { return checkClose(oneUlpAbove, 0.3, 1e-16, "one ulp"); });
        failed |= check(!outcome.failed, "checkClose accepts a one ulp difference at a tolerance of 1e-16");
        failed |= check(contains(outcome.text, "got=0.30000000000000004"),
                        "checkClose prints the measurement to seventeen significant digits");
        failed |= check(contains(outcome.text, "want=0.29999999999999999"),
                        "checkClose prints the expectation to seventeen significant digits");
        return failed ? 1 : 0;
    }

    int runCheckCloseRelScalesWithMagnitude() {
        bool failed{ false };
        // An absolute error of 1 is nothing at 1e6 and everything at 1e-6. The two helpers have to
        // disagree here, or checkCloseRel is not doing anything checkClose was not already doing.
        const Outcome large = runCaptured([] { return checkCloseRel(1000001.0, 1000000.0, 1e-5, "large"); });
        failed |= check(!large.failed, "checkCloseRel accepts an absolute error of 1 in a million");
        const Outcome absolute = runCaptured([] { return checkClose(1000001.0, 1000000.0, 1e-5, "large abs"); });
        failed |= check(absolute.failed, "checkClose rejects the same error, so the two helpers differ");
        const Outcome small = runCaptured([] { return checkCloseRel(2e-6, 1e-6, 1e-5, "small"); });
        failed |= check(small.failed, "checkCloseRel rejects a doubling at a relative tolerance of 1e-5");
        // A relative tolerance against an expected zero has no scale to be relative to, so it falls
        // back to an absolute comparison rather than dividing by zero.
        const Outcome againstZero = runCaptured([] { return checkCloseRel(1e-7, 0.0, 1e-5, "zero"); });
        failed |= check(!againstZero.failed, "checkCloseRel falls back to an absolute comparison against zero");
        return failed ? 1 : 0;
    }

    int runCheckThrowsAcceptsTheNamedPhrase() {
        bool failed{ false };
        const Outcome outcome = runCaptured([] {
            return checkThrows([] { throw std::invalid_argument("cutoffHz must be below sampleRateHz/2"); },
                               "must be below sampleRateHz/2", "named phrase");
        });
        failed |= check(!outcome.failed, "checkThrows accepts an invalid_argument whose message carries the phrase");
        failed |= check(contains(outcome.text, "(PASS)"), "checkThrows prints (PASS) when it accepts");
        return failed ? 1 : 0;
    }

    int runCheckThrowsRejectsAWrongPhrase() {
        bool failed{ false };
        // The failure this guards against is a throws-assertion that passes for any throw at all,
        // including one from a line that has nothing to do with the behaviour under test.
        const Outcome outcome = runCaptured([] {
            return checkThrows([] { throw std::invalid_argument("vector subscript out of range"); },
                               "cutoffHz", "wrong phrase");
        });
        failed |= check(outcome.failed, "checkThrows rejects an invalid_argument whose message lacks the phrase");
        failed |= check(contains(outcome.text, "(FAIL)"), "checkThrows prints (FAIL) when the phrase is absent");
        failed |= check(contains(outcome.text, "vector subscript out of range"),
                        "checkThrows prints the message it actually got");
        return failed ? 1 : 0;
    }

    int runCheckThrowsRejectsANonThrowingCallable() {
        bool failed{ false };
        const Outcome outcome = runCaptured([] { return checkThrows([] {}, "anything", "no throw"); });
        failed |= check(outcome.failed, "checkThrows rejects a callable that returns without throwing");
        failed |= check(contains(outcome.text, "nothing was thrown"), "checkThrows says that nothing was thrown");
        return failed ? 1 : 0;
    }

    int runCheckThrowsDoesNotCatchOtherExceptionTypes() {
        bool failed{ false };
        // std::invalid_argument is the library's set-up contract. A std::runtime_error out of the
        // same call means something else went wrong, and swallowing it here would make that a pass.
        bool propagated{ false };
        try {
            CaptureCout capture;
            (void)checkThrows([] { throw std::runtime_error("an unrelated failure"); }, "an unrelated failure",
                              "other type");
        } catch (const std::runtime_error& e) {
            propagated = (std::strcmp(e.what(), "an unrelated failure") == 0);
        }
        failed |= check(propagated, "checkThrows lets an exception that is not invalid_argument propagate");
        return failed ? 1 : 0;
    }

    struct Case {
        const char* name;
        int (*run)();
    };

    constexpr Case cases[]{
        { "checkReportsATrueCondition", &runCheckReportsATrueCondition },
        { "checkReportsAFalseCondition", &runCheckReportsAFalseCondition },
        { "checkCloseAcceptsWithinTolerance", &runCheckCloseAcceptsWithinTolerance },
        { "checkCloseRejectsOutsideTolerance", &runCheckCloseRejectsOutsideTolerance },
        { "checkCloseRejectsNotANumber", &runCheckCloseRejectsNotANumber },
        { "checkClosePrintsSeventeenDigits", &runCheckClosePrintsSeventeenDigits },
        { "checkCloseRelScalesWithMagnitude", &runCheckCloseRelScalesWithMagnitude },
        { "checkThrowsAcceptsTheNamedPhrase", &runCheckThrowsAcceptsTheNamedPhrase },
        { "checkThrowsRejectsAWrongPhrase", &runCheckThrowsRejectsAWrongPhrase },
        { "checkThrowsRejectsANonThrowingCallable", &runCheckThrowsRejectsANonThrowingCallable },
        { "checkThrowsDoesNotCatchOtherExceptionTypes", &runCheckThrowsDoesNotCatchOtherExceptionTypes },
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
