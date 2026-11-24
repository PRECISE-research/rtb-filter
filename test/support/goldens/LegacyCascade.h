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


// GENERATED FILE -- DO NOT EDIT BY HAND.
//
// Written by tools/generateGoldens.py from tools/goldens/legacyCascade.py. To change it, change that
// module and rerun
//
//     python tools/generateGoldens.py
//
// then commit the result. Every number below is scipy or numpy output, or the analytic replica the
// module documents; none of it is this library's own output, because a golden taken from the code
// under test asserts only that the code has not changed, not that it is right.
//
// There is deliberately no date and no library version in this file. Either would make a
// regeneration differ from the committed copy even when every number is identical, and the
// freshness check is exactly "rerun the generator and see git diff stay empty". The versions this
// was last generated with are in tools/README.md.
//
// A replica of the pre-1.0 identical-biquad cascade, for the characterisation tests.

#ifndef goldens_LegacyCascade_h
#define goldens_LegacyCascade_h

#include <cstddef>

#include "support/goldens/ResponseGrid.h"

namespace goldens {
    // One row per (order, cutoff, sample rate). numerator and denominator are the expanded
    // polynomials in ascending powers of z, a0 first, exactly as the library stores them, and
    // their sizes are 2*sections+1.
    // 
    // Two magnitudes, because they disagree and the disagreement is the point. gainAtCutoffDb
    // and minusThreeDbHz come from the cascade evaluated section by section, which is
    // well conditioned; that is what this design IS, and gainAtCutoffDb is sectionCount times
    // -3.0103 dB to twelve digits. expandedGainAtCutoffDb and expandedMinusThreeDbHz come from
    // the same design evaluated as an ascending power sum of its expanded coefficients, which is
    // the ill-conditioned form, and at order 7 and 8 that costs 0.005 dB at 6 Hz/1 kHz and 2.8 dB
    // at 6 Hz/2 kHz. That is a property of the expanded polynomial, not a statement about how any
    // particular evaluator sums it. expandedDcGain is sum(b)/sum(a) from the same expanded
    // polynomial, 1 for a sound design.
    // 
    // The three expanded quantities depend on the order the terms are summed in, so they are a
    // band and not a pin: a test must not demand them to the last digit, either of a compiler
    // that contracts or reassociates differently or of an evaluator that does not sum ascending
    // powers at all.
    struct LegacyCascade {
        std::size_t order;
        std::size_t sectionCount;
        double cutoffHz;
        double sampleRateHz;
        const double* numerator;
        const double* denominator;
        std::size_t coefficientCount;
        double gainAtCutoffDb;
        double minusThreeDbHz;
        double expandedGainAtCutoffDb;
        double expandedMinusThreeDbHz;
        double expandedDcGain;
    };

    inline constexpr double cascade0Numerator[]{
        0.00034604133763910385, 0.00069208267527820771, 0.00034604133763910385,
    };
    inline constexpr double cascade0Denominator[]{
        1, -1.9466975407561835, 0.94808170610673992,
    };

    inline constexpr double cascade1Numerator[]{
        0.00034604133763910385, 0.00069208267527820771, 0.00034604133763910385,
    };
    inline constexpr double cascade1Denominator[]{
        1, -1.9466975407561835, 0.94808170610673992,
    };

    inline constexpr double cascade2Numerator[]{
        1.1974460735506027e-07, 4.7897842942024109e-07, 7.1846764413036158e-07,
        4.7897842942024109e-07, 1.1974460735506027e-07,
    };
    inline constexpr double cascade2Denominator[]{
        1, -3.893395081512367, 5.685794727399653,
        -3.6912566514278349, 0.89885892145426671,
    };

    inline constexpr double cascade3Numerator[]{
        1.1974460735506027e-07, 4.7897842942024109e-07, 7.1846764413036158e-07,
        4.7897842942024109e-07, 1.1974460735506027e-07,
    };
    inline constexpr double cascade3Denominator[]{
        1, -3.893395081512367, 5.685794727399653,
        -3.6912566514278349, 0.89885892145426671,
    };

    inline constexpr double cascade4Numerator[]{
        4.1436584104214327e-11, 2.4861950462528598e-10, 6.2154876156321486e-10,
        8.2873168208428652e-10, 6.2154876156321497e-10, 2.4861950462528598e-10,
        4.1436584104214327e-11,
    };
    inline constexpr double cascade4Denominator[]{
        1, -5.8400926222685507, 14.213139063878739,
        -18.451035915929047, 13.475217132814507, -5.2494193556453297,
        0.85219169980162535,
    };

    inline constexpr double cascade5Numerator[]{
        4.1436584104214327e-11, 2.4861950462528598e-10, 6.2154876156321486e-10,
        8.2873168208428652e-10, 6.2154876156321497e-10, 2.4861950462528598e-10,
        4.1436584104214327e-11,
    };
    inline constexpr double cascade5Denominator[]{
        1, -5.8400926222685507, 14.213139063878739,
        -18.451035915929047, 13.475217132814507, -5.2494193556453297,
        0.85219169980162535,
    };

    inline constexpr double cascade6Numerator[]{
        1.4338770990617553e-14, 1.1471016792494042e-13, 4.014855877372915e-13,
        8.0297117547458299e-13, 1.0037139693432287e-12, 8.0297117547458299e-13,
        4.0148558773729155e-13, 1.1471016792494042e-13, 1.4338770990617553e-14,
    };
    inline constexpr double cascade6Denominator[]{
        1, -7.786790163024734, 26.530114715543995,
        -51.656603755149185, 62.869020507572102, -48.974681019861663,
        23.846830299271847, -6.6358379450266236, 0.80794736067792772,
    };

    inline constexpr double cascade7Numerator[]{
        1.4338770990617553e-14, 1.1471016792494042e-13, 4.014855877372915e-13,
        8.0297117547458299e-13, 1.0037139693432287e-12, 8.0297117547458299e-13,
        4.0148558773729155e-13, 1.1471016792494042e-13, 1.4338770990617553e-14,
    };
    inline constexpr double cascade7Denominator[]{
        1, -7.786790163024734, 26.530114715543995,
        -51.656603755149185, 62.869020507572102, -48.974681019861663,
        23.846830299271847, -6.6358379450266236, 0.80794736067792772,
    };

    inline constexpr double cascade8Numerator[]{
        8.7655548754014668e-05, 0.00017531109750802934, 8.7655548754014668e-05,
    };
    inline constexpr double cascade8Denominator[]{
        1, -1.9733442497812992, 0.97369487197631521,
    };

    inline constexpr double cascade9Numerator[]{
        8.7655548754014668e-05, 0.00017531109750802934, 8.7655548754014668e-05,
    };
    inline constexpr double cascade9Denominator[]{
        1, -1.9733442497812992, 0.97369487197631521,
    };

    inline constexpr double cascade10Numerator[]{
        7.6834952273674417e-09, 3.0733980909469767e-08, 4.6100971364204644e-08,
        3.0733980909469767e-08, 7.6834952273674417e-09,
    };
    inline constexpr double cascade10Denominator[]{
        1, -3.9466884995625984, 5.8414772720975492,
        -3.8428703533119997, 0.94808170371297285,
    };

    inline constexpr double cascade11Numerator[]{
        7.6834952273674417e-09, 3.0733980909469767e-08, 4.6100971364204644e-08,
        3.0733980909469767e-08, 7.6834952273674417e-09,
    };
    inline constexpr double cascade11Denominator[]{
        1, -3.9466884995625984, 5.8414772720975492,
        -3.8428703533119997, 0.94808170371297285,
    };

    inline constexpr double cascade12Numerator[]{
        6.7350099050374582e-13, 4.0410059430224751e-12, 1.0102514857556187e-11,
        1.3470019810074914e-11, 1.0102514857556187e-11, 4.0410059430224751e-12,
        6.7350099050374582e-13,
    };
    inline constexpr double cascade12Denominator[]{
        1, -5.920032749343898, 14.6033472003637,
        -19.21298629174585, 14.219204282683815, -5.6126747350345569,
        0.92314229311988993,
    };

    inline constexpr double cascade13Numerator[]{
        6.7350099050374582e-13, 4.0410059430224751e-12, 1.0102514857556187e-11,
        1.3470019810074914e-11, 1.0102514857556187e-11, 4.0410059430224751e-12,
        6.7350099050374582e-13,
    };
    inline constexpr double cascade13Denominator[]{
        1, -5.920032749343898, 14.6033472003637,
        -19.21298629174585, 14.219204282683815, -5.6126747350345569,
        0.92314229311988993,
    };

    inline constexpr double cascade14Numerator[]{
        5.9036098908978257e-17, 4.7228879127182606e-16, 1.6530107694513913e-15,
        3.3060215389027826e-15, 4.1325269236284776e-15, 3.3060215389027822e-15,
        1.6530107694513913e-15, 4.7228879127182606e-16, 5.9036098908978257e-17,
    };
    inline constexpr double cascade14Denominator[]{
        1, -7.8933769991251967, 27.259304656774773,
        -53.79472304711139, 66.352244585311226, -52.379645970358467,
        25.844048001026003, -7.2867101434322299, 0.89885891691529329,
    };

    inline constexpr double cascade15Numerator[]{
        5.9036098908978257e-17, 4.7228879127182606e-16, 1.6530107694513913e-15,
        3.3060215389027826e-15, 4.1325269236284776e-15, 3.3060215389027822e-15,
        1.6530107694513913e-15, 4.7228879127182606e-16, 5.9036098908978257e-17,
    };
    inline constexpr double cascade15Denominator[]{
        1, -7.8933769991251967, 27.259304656774773,
        -53.79472304711139, 66.352244585311226, -52.379645970358467,
        25.844048001026003, -7.2867101434322299, 0.89885891691529329,
    };

    inline constexpr double cascade16Numerator[]{
        0.39133577250176854, 0.78267154500353708, 0.39133577250176854,
    };
    inline constexpr double cascade16Denominator[]{
        1, 0.36952737735124119, 0.19581571265583309,
    };

    inline constexpr double cascade17Numerator[]{
        0.39133577250176854, 0.78267154500353708, 0.39133577250176854,
    };
    inline constexpr double cascade17Denominator[]{
        1, 0.36952737735124119, 0.19581571265583309,
    };

    inline constexpr double cascade18Numerator[]{
        0.15314368683955595, 0.61257474735822381, 0.91886212103733567,
        0.61257474735822381, 0.15314368683955595,
    };
    inline constexpr double cascade18Denominator[]{
        1, 0.73905475470248239, 0.52818190792375275,
        0.1447185334837485, 0.038343793322911789,
    };

    inline constexpr double cascade19Numerator[]{
        0.15314368683955595, 0.61257474735822381, 0.91886212103733567,
        0.61257474735822381, 0.15314368683955595,
    };
    inline constexpr double cascade19Denominator[]{
        1, 0.73905475470248239, 0.52818190792375275,
        0.1447185334837485, 0.038343793322911789,
    };

    inline constexpr double cascade20Numerator[]{
        0.059930602993126553, 0.35958361795875932, 0.89895904489689826,
        1.1986120598625312, 0.89895904489689826, 0.35958361795875932,
        0.059930602993126553,
    };
    inline constexpr double cascade20Denominator[]{
        1, 1.1085821320537237, 0.9970985858037591,
        0.48461474216693612, 0.19524757016728642, 0.042507244152940882,
        0.0075083172154539459,
    };

    inline constexpr double cascade21Numerator[]{
        0.059930602993126553, 0.35958361795875932, 0.89895904489689826,
        1.1986120598625312, 0.89895904489689826, 0.35958361795875932,
        0.059930602993126553,
    };
    inline constexpr double cascade21Denominator[]{
        1, 1.1085821320537237, 0.9970985858037591,
        0.48461474216693612, 0.19524757016728642, 0.042507244152940882,
        0.0075083172154539459,
    };

    inline constexpr double cascade22Numerator[]{
        0.023452988818811981, 0.18762391055049585, 0.6566836869267354,
        1.313367373853471, 1.6417092173168388, 1.313367373853471,
        0.6566836869267354, 0.18762391055049585, 0.023452988818811981,
    };
    inline constexpr double cascade22Denominator[]{
        1, 1.4781095094049648, 1.602565746295852,
        1.0701477677652536, 0.56957355503326867, 0.20955174779200209,
        0.061448449762346036, 0.011098115075791483, 0.0014702464863901746,
    };

    inline constexpr double cascade23Numerator[]{
        0.023452988818811981, 0.18762391055049585, 0.6566836869267354,
        1.313367373853471, 1.6417092173168388, 1.313367373853471,
        0.6566836869267354, 0.18762391055049585, 0.023452988818811981,
    };
    inline constexpr double cascade23Denominator[]{
        1, 1.4781095094049648, 1.602565746295852,
        1.0701477677652536, 0.56957355503326867, 0.20955174779200209,
        0.061448449762346036, 0.011098115075791483, 0.0014702464863901746,
    };

    inline constexpr std::size_t legacyCascadeCount = 24;
    inline constexpr LegacyCascade legacyCascades[]{
        { 1, 1, 6, 1000, cascade0Numerator, cascade0Denominator, 3, -3.0102999566398481, 5.999999999999984, -3.0102999566398481, 5.999999999999984, 1.0000000000000038 },
        { 2, 1, 6, 1000, cascade1Numerator, cascade1Denominator, 3, -3.0102999566398481, 5.999999999999984, -3.0102999566398481, 5.999999999999984, 1.0000000000000038 },
        { 3, 2, 6, 1000, cascade2Numerator, cascade2Denominator, 5, -6.0205999132796961, 4.8136627595023498, -6.0205999125571807, 4.8136627595073431, 0.99999999994460365 },
        { 4, 2, 6, 1000, cascade3Numerator, cascade3Denominator, 5, -6.0205999132796961, 4.8136627595023498, -6.0205999125571807, 4.8136627595073431, 0.99999999994460365 },
        { 5, 3, 6, 1000, cascade4Numerator, cascade4Denominator, 7, -9.0308998699195442, 4.2843685849620137, -9.0308997996927776, 4.2843690736130711, 0.99999905577131931 },
        { 6, 3, 6, 1000, cascade5Numerator, cascade5Denominator, 7, -9.0308998699195442, 4.2843685849620137, -9.0308997996927776, 4.2843690736130711, 0.99999905577131931 },
        { 7, 4, 6, 1000, cascade6Numerator, cascade6Denominator, 9, -12.041199826559392, 3.9574430976394668, -12.036594045464778, 3.955581884316667, 0.99954516141942062 },
        { 8, 4, 6, 1000, cascade7Numerator, cascade7Denominator, 9, -12.041199826559392, 3.9574430976394668, -12.036594045464778, 3.955581884316667, 0.99954516141942062 },
        { 1, 1, 6, 2000, cascade8Numerator, cascade8Denominator, 3, -3.010299956639698, 6.0000000000000338, -3.010299956639698, 6.0000000000000338, 1.0000000000000933 },
        { 2, 1, 6, 2000, cascade9Numerator, cascade9Denominator, 3, -3.010299956639698, 6.0000000000000338, -3.010299956639698, 6.0000000000000338, 1.0000000000000933 },
        { 3, 2, 6, 2000, cascade10Numerator, cascade10Denominator, 5, -6.0205999132793959, 4.8135103728427353, -6.0205998921233208, 4.8135103835956059, 0.99999999708482279 },
        { 4, 2, 6, 2000, cascade11Numerator, cascade11Denominator, 5, -6.0205999132793959, 4.8135103728427353, -6.0205998921233208, 4.8135103835956059, 0.99999999708482279 },
        { 5, 3, 6, 2000, cascade12Numerator, cascade12Denominator, 7, -9.0308998699190948, 4.2841820442668341, -9.0309055682167756, 4.2839393745133867, 1.0000718348738473 },
        { 6, 3, 6, 2000, cascade13Numerator, cascade13Denominator, 7, -9.0308998699190948, 4.2841820442668341, -9.0309055682167756, 4.2839393745133867, 1.0000718348738473 },
        { 7, 4, 6, 2000, cascade14Numerator, cascade14Denominator, 9, -12.041199826558792, 3.9572444794906212, -9.2299501555696377, 2.0925197450047555, 1.1634869740215019 },
        { 8, 4, 6, 2000, cascade15Numerator, cascade15Denominator, 9, -12.041199826558792, 3.9572444794906212, -9.2299501555696377, 2.0925197450047555, 1.1634869740215019 },
        { 1, 1, 300, 1000, cascade16Numerator, cascade16Denominator, 3, -3.0102999566398125, 300.00000000000006, -3.0102999566398125, 300.00000000000006, 1 },
        { 2, 1, 300, 1000, cascade17Numerator, cascade17Denominator, 3, -3.0102999566398125, 300.00000000000006, -3.0102999566398125, 300.00000000000006, 1 },
        { 3, 2, 300, 1000, cascade18Numerator, cascade18Denominator, 5, -6.020599913279626, 265.74885591722159, -6.0205999132796268, 265.74885591722165, 1 },
        { 4, 2, 300, 1000, cascade19Numerator, cascade19Denominator, 5, -6.020599913279626, 265.74885591722159, -6.0205999132796268, 265.74885591722165, 1 },
        { 5, 3, 300, 1000, cascade20Numerator, cascade20Denominator, 7, -9.0308998699194376, 247.23305920172817, -9.0308998699194287, 247.23305920172814, 1 },
        { 6, 3, 300, 1000, cascade21Numerator, cascade21Denominator, 7, -9.0308998699194376, 247.23305920172817, -9.0308998699194287, 247.23305920172814, 1 },
        { 7, 4, 300, 1000, cascade22Numerator, cascade22Denominator, 9, -12.04119982655925, 234.62255844984591, -12.041199826559211, 234.62255844984608, 0.99999999999999989 },
        { 8, 4, 300, 1000, cascade23Numerator, cascade23Denominator, 9, -12.04119982655925, 234.62255844984591, -12.041199826559211, 234.62255844984608, 0.99999999999999989 },
    };
}// namespace goldens

#endif
