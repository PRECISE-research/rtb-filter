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

#ifndef rtb_Filter_All_h
#define rtb_Filter_All_h

// Every public header, for the two cases where naming them one at a time buys nothing: a first
// look at the library, and a consumer's own umbrella header that re-exports the lot anyway (rtosim
// has one, listing the five pre-1.0 headers by hand). Production code that needs one filter should
// include that filter's header, which is smaller and says what the file depends on.
//
// Filter.h is deliberately absent. It is the compatibility header -- it declares nothing of its own
// and exists so that #include "rtb/Filter/Filter.h" keeps resolving -- and everything it provides
// comes from DirectFormFilter.h, which is here. Code written against rtb::Filter goes on including
// the header it always did.
//
// The list is alphabetical and covers the directory, and nothing here is maintained by hand for
// long: cmake/CheckHeaderList.cmake fails the configure when the directory, Filter_HEADERS and the
// includes below stop agreeing, naming what is missing from which. Filter.h is the one exception it
// is told about, at the call in lib/CMakeLists.txt. test/headerSelfContained then compiles this
// file on its own, so the umbrella is a translation unit like any other.
#include "AdaptiveLineCanceller.h"
#include "Biquad.h"
#include "CombFilter.h"
#include "Denormals.h"
#include "DeprecatedNamespace.h"
#include "Designer.h"
#include "DirectFormFilter.h"
#include "FrequencyResponse.h"
#include "LmsFilter.h"
#include "Polynomial.h"
#include "SosFilter.h"
#include "SosFilterBank.h"
#include "StateSpaceFilter.h"
#include "TransferFunction.h"
#include "Types.h"
#include "Version.h"

#endif
