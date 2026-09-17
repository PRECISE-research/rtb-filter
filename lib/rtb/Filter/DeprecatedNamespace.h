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

#ifndef rtb_Filter_DeprecatedNamespace_h
#define rtb_Filter_DeprecatedNamespace_h

namespace rtb {
    // The pre-1.0 spelling. Every public header reopens this namespace and re-exports the names it
    // defines in rtb::filter, so code written against the old name keeps compiling; it is removed
    // in 2.0.
    //
    // The attribute lives here, once, and every reopening elsewhere is plain, so that the migration
    // message has exactly one place to be right. A namespace ALIAS cannot carry the attribute at
    // all -- the grammar has no place for it -- which is why this is a real namespace whose members
    // are using-declarations rather than "namespace Filter = filter;".
    //
    // What each compiler makes of it, measured against these headers. MSVC 19.44 at /W4 reports
    // C4996 for a qualified type name, for a qualified function name and for the using-directive.
    // GCC 11.4 reports -Wdeprecated-declarations for the using-directive and for a qualified
    // function name, but says nothing about a qualified type name. Clang 19.1.5 accepts the
    // attribute and never reports any use of it, so on that compiler the old spelling compiles
    // silently. None of the three warns about a reopening, which is why the reopenings below are
    // written plainly and need no pragma.
    namespace [[deprecated("rtb::Filter is now rtb::filter; see doc/migration.md")]] Filter {}
}// namespace rtb

#endif
