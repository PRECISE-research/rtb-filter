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

// The migration message, in one place so that every reopening says the same thing.
#define RTB_FILTER_NAMESPACE_MOVED "rtb::Filter is now rtb::filter; see doc/migration.md"

namespace rtb {
    // The pre-1.0 spelling. Every public header reopens this namespace and re-exports the names it
    // defines in rtb::filter, so code written against the old name keeps compiling; it is removed
    // in 2.0.
    //
    // A namespace ALIAS cannot carry the attribute at all -- the grammar has no place for it --
    // which is why this is a real namespace whose members are using-declarations rather than
    // "namespace Filter = filter;".
    //
    // Every reopening repeats the attribute. Clang honours it only when it is on the most recent
    // declaration of the namespace: with the attribute here alone and the reopenings plain, clang-cl
    // 19.1.5 compiled every old spelling without a word, while MSVC 19.44 and GCC 11.4 warned. With
    // it repeated all three warn, and none of them objects to the repetition. GCC 11.4 still says
    // nothing about a qualified TYPE name; it does report a qualified function name and anything
    // reached through a using-directive.
    namespace [[deprecated(RTB_FILTER_NAMESPACE_MOVED)]] Filter {}
}// namespace rtb

#endif
