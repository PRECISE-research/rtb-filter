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

        // Every helper returns the FAILURE flag, not success, so that a case can OR them together
        // and still run and print every check after one has gone wrong.

        // max_digits10 digits round-trip, so a one-ulp move shows up when two test logs are diffed.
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
            // Written as a positive test so that a NaN in got or want fails instead of passing.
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
            // A relative tolerance against an expected value of zero degrades to an absolute one.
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

        // Catches std::invalid_argument and nothing else, and insists on a phrase from the message;
        // any other exception propagates and fails the case.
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
