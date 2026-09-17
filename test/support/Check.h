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

#ifndef Check_h
#define Check_h

#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>

namespace rtb {
    namespace test {

        // Every helper returns the FAILURE flag, not success, so that a case body reads
        //
        //     bool failed{ false };
        //     failed |= checkClose(got, want, 1e-12, "dc gain");
        //     return failed ? 1 : 0;
        //
        // and every check in the case still runs and prints even after one of them has gone wrong.
        // That is the CEINMS-NN convention; it is the same in all five helpers here, and getting it
        // backwards in one of them would turn a whole case green.

        // Seventeen significant digits, which is max_digits10 for double: a value printed this way
        // round-trips, so a one-ulp move shows up when two test logs are diffed rather than hiding
        // behind a PASS. Formatting goes through a local stream so that the caller's std::cout keeps
        // whatever precision and flags it had.
        [[nodiscard]] inline std::string atFullPrecision(double value) {
            std::ostringstream stream;
            stream << std::setprecision(std::numeric_limits<double>::max_digits10) << value;
            return stream.str();
        }

        inline bool check(bool condition, const std::string& what) {
            std::cout << "\t" << what << (condition ? " (PASS)" : " (FAIL)") << std::endl;
            return !condition;
        }

        inline bool checkClose(double got, double want, double tolerance, const std::string& what) {
            const double error = std::abs(got - want);
            // Written as a positive test so that a NaN in got or want fails instead of passing:
            // every comparison against NaN is false, and "!(error > tolerance)" would be true.
            const bool passed = (error <= tolerance);
            std::cout << "\t" << what << (passed ? " (PASS)" : " (FAIL)")
                      << " got=" << atFullPrecision(got)
                      << " want=" << atFullPrecision(want)
                      << " |error|=" << atFullPrecision(error)
                      << " tolerance=" << atFullPrecision(tolerance) << std::endl;
            return !passed;
        }

        inline bool checkCloseRel(double got, double want, double relativeTolerance, const std::string& what) {
            const double error = std::abs(got - want);
            const double scale = std::abs(want);
            // A relative tolerance against an expected value of zero is meaningless, so it degrades
            // to an absolute one rather than dividing by zero.
            const double allowed = (scale > 0.0) ? relativeTolerance * scale : relativeTolerance;
            const bool passed = (error <= allowed);
            std::cout << "\t" << what << (passed ? " (PASS)" : " (FAIL)")
                      << " got=" << atFullPrecision(got)
                      << " want=" << atFullPrecision(want)
                      << " |error|=" << atFullPrecision(error)
                      << " relativeError=" << atFullPrecision((scale > 0.0) ? error / scale : error)
                      << " relativeTolerance=" << atFullPrecision(relativeTolerance) << std::endl;
            return !passed;
        }

        // Catches std::invalid_argument and nothing else, and insists on a phrase from the message.
        // A bare catch(const std::exception&) passes for any throw at all, including one from a line
        // that has nothing to do with the behaviour under test, and an exception of another type
        // means the set-up contract was not the thing that rejected the argument, so it is left to
        // propagate and fail the case loudly.
        template <typename F>
        bool checkThrows(F&& f, std::string_view phrase, const std::string& what) {
            bool passed{ false };
            std::string outcome;
            try {
                f();
                outcome = "nothing was thrown";
            } catch (const std::invalid_argument& e) {
                const std::string message(e.what());
                if (message.find(phrase) != std::string::npos) {
                    passed = true;
                    outcome = "message \"" + message + "\"";
                } else {
                    outcome = "message \"" + message + "\" does not contain the phrase";
                }
            }
            std::cout << "\t" << what << (passed ? " (PASS)" : " (FAIL)")
                      << " phrase=\"" << phrase << "\" " << outcome << std::endl;
            return !passed;
        }
    }// namespace test
}// namespace rtb

#endif
