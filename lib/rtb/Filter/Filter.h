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

#ifndef rtb_Filter_Filter_h
#define rtb_Filter_Filter_h

// The class this header used to declare is now rtb::filter::DirectFormFilter, in
// DirectFormFilter.h, and rtb::Filter::Filter is an alias template for it declared there. This file
// stays because every surveyed consumer writes #include "rtb/Filter/Filter.h", and an include path
// that stops resolving is a build break with nothing to migrate towards.
//
// It carries no [[deprecated]] of its own: there is no portable way to deprecate a header, and the
// names it provides already warn through the namespace.
#include "DirectFormFilter.h"

#endif
