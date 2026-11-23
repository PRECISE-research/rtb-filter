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

// Every public header, for a first look at the library and for a consumer's own umbrella header.
// Production code that needs one filter should include that filter's header.
//
// Filter.h is deliberately absent: it is the compatibility header, and everything it provides comes
// from DirectFormFilter.h, which is here. TensorSample.h is absent too, because it includes libtorch.
// cmake/CheckHeaderList.cmake fails the configure when the directory, Filter_HEADERS and the
// includes below stop agreeing, and is told about both exceptions at the call in lib/CMakeLists.txt.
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
#include "Sample.h"
#include "SosFilter.h"
#include "SosFilterBank.h"
#include "StateSpaceFilter.h"
#include "TransferFunction.h"
#include "Types.h"
#include "Version.h"

#endif
