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


// GENERATED FILE -- DO NOT EDIT BY HAND.
//
// Written by tools/generateGoldens.py from tools/goldens/frequencyResponse.py. To change it, change that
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
// scipy.signal.freqz for a real and a complex-coefficient transfer function.

#ifndef goldens_FrequencyResponse_h
#define goldens_FrequencyResponse_h

#include <cstddef>

#include "support/goldens/ResponseGrid.h"

namespace goldens {
    // Radians per sample, responseGridNormalised[i] * 2*pi, so the grid stops just under pi.
    inline constexpr double responseGridRadiansPerSample[]{
        0.00062831853071795862, 0.00082698699352646448, 0.0010884725724712627, 0.0014326374541515619,
        0.0018856240634322981, 0.0024818408162451816, 0.003266575748916084, 0.0042994365527239085,
        0.0056588783153221521, 0.0074481628917945379, 0.00980320257329074, 0.012902883850573154,
        0.016982655455368839, 0.022352412813741406, 0.029420037396917252, 0.038722378995430323,
        0.050966034299564228, 0.067081019286828678, 0.088291412318073206, 0.11620833392212071,
        0.15295232592163185, 0.20131442569786193, 0.26496817063654871, 0.34874863640348086,
        0.45901970452186341, 0.6041574565343184, 0.79518641289315561, 1.0466169446573172,
        1.3775474669623173, 1.8131151357917483, 2.3864052415458845, 3.140964335059075,
    };

    // A real 4th-order Butterworth. For real coefficients the two sign conventions agree, so
    // these numbers must not move when the response is rewritten in z^-1.
    inline constexpr double realNumerator[]{
        1.2023116209030059e-07, 4.8092464836120234e-07, 7.2138697254180352e-07, 4.8092464836120234e-07,
        1.2023116209030059e-07,
    };
    inline constexpr double realDenominator[]{
        1, -3.9014903026336398, 5.7092940017625127, -3.7139799222397141,
        0.90617814680943454,
    };
    inline constexpr std::size_t realNumeratorSize = 5;
    inline constexpr std::size_t realDenominatorSize = 5;
    inline constexpr double realMagnitude[]{
        1.0000000002737788, 1.0000000000614617, 0.99999999993383304, 0.99999999989092836,
        1.0000000000612455, 1.000000000003461, 0.99999999833797926, 0.99999998594021633,
        0.99999987107350286, 0.99999884050788768, 0.99998955594077188, 0.99990594318379378,
        0.99915377411418793, 0.9924540835337875, 0.93761012866205251, 0.66830287542426214,
        0.28668657804897674, 0.099159502767988086, 0.033150387205269902, 0.011030576556321114,
        0.0036636304537047883, 0.0012138065124893502, 0.00040045145071917251, 0.00013114358466059716,
        4.2395773778418824e-05, 1.3394756949204991e-05, 4.0605265287949701e-06, 1.1397710129863899e-06,
        2.7493316768452887e-07, 4.7454592345694448e-08, 3.1255868661281289e-09, 1.2304309220784123e-21,
    };
    inline constexpr double realPhaseRad[]{
        -0.043548612091257717, -0.057319888941379446, -0.075447579479909585, -0.0993117872909033,
        -0.13073239004912207, -0.17211247406225777, -0.22663282783783936, -0.29852123989460239,
        -0.3934385177537455, -0.51906383189384231, -0.68606474975255849, -0.90993670969697937,
        -1.2151985304057744, -1.6468238763013847, -2.297063555144327, 3.0427086045793965,
        2.1466928241354388, 1.5490331985473611, 1.1470949974337237, 0.86005264744143251,
        0.64848071637384697, 0.49014873903111195, 0.37069008043531609, 0.2800838412218844,
        0.21104874867910398, 0.15816629365226642, 0.11733481374346537, 0.085394282689810599,
        0.059840962947570762, 0.038569407309751419, 0.019538741412625196, 1.6088825681803568e-05,
    };

    // b = {1, 0.5j}, a = {1, -0.3+0.2j}. Complex coefficients are asymmetric in w, so the sign
    // of the exponent stops cancelling and this is where the two conventions part company.
    inline constexpr double complexNumerator[]{
        1, 0, 0, 0.5,
    };
    inline constexpr double complexDenominator[]{
        1, 0, -0.29999999999999999, 0.20000000000000001,
    };
    inline constexpr std::size_t complexNumeratorSize = 2;
    inline constexpr std::size_t complexDenominatorSize = 2;
    inline constexpr double complexMagnitude[]{
        1.5357594575903784, 1.5357662323144394, 1.5357750937421843, 1.5357866611523532,
        1.5358017200319269, 1.5358212530418065, 1.5358464650804713, 1.5358787892361203,
        1.53591984812503, 1.5359713232348888, 1.536034646533867, 1.5361103622659189,
        1.5361968936826762, 1.536288259368537, 1.5363699705758451, 1.5364118379514511,
        1.5363556377104288, 1.536094451061278, 1.5354389917999058, 1.5340646446120958,
        1.5314322200663784, 1.5266780085817604, 1.5184792742952335, 1.5049262323953667,
        1.4834725808673319, 1.4510732961563846, 1.4045849525355718, 1.3413075960317777,
        1.2591865207196435, 1.1558467822333574, 1.0253088353023552, 0.85017738518154362,
    };
    inline constexpr double complexPhaseRad[]{
        0.18502082507063319, 0.18491742240359549, 0.18478134762393422, 0.18460228685673508,
        0.18436667735085574, 0.18405668922109228, 0.18364889184414135, 0.18311251007203005,
        0.18240714904258343, 0.18147983431868969, 0.18026117659523386, 0.17866042908690946,
        0.17655916602943542, 0.17380328392563685, 0.17019303663692933, 0.16547090639498774,
        0.15930736916529001, 0.1512851836825469, 0.1408839699069066, 0.12746893078270119,
        0.1102911069960395, 0.088511901041414986, 0.061271190905924457, 0.027822836794735597,
        -0.012244953055233248, -0.058718056895386589, -0.11046959035179733, -0.16531067706959876,
        -0.22004610214720738, -0.2703983378773227, -0.30901347132455936, -0.31102875267027569,
    };

    // The single counter-example point, at 20 Hz for a 1000 Hz rate.
    inline constexpr double counterExampleRadiansPerSample = 0.12566370614359174;
    inline constexpr double complexMagnitudeAtCounterExample = 1.5334737571253794;
    inline constexpr double complexPhaseRadAtCounterExample = 0.12299646020293489;
    inline constexpr double realMagnitudeAtCounterExample = 0.0080609926612627645;
    inline constexpr double realPhaseRadAtCounterExample = 0.79330320168217106;

    // The same point for the second-order design, which is what testLegacyBehaviour pins so that
    // the real-coefficient answer is shown not to move when the convention is fixed.
    inline constexpr double secondOrderNumerator[]{
        0.00034604133763910391, 0.00069208267527820781, 0.00034604133763910391,
    };
    inline constexpr double secondOrderDenominator[]{
        1, -1.9466975407561833, 0.9480817061067397,
    };
    inline constexpr double secondOrderMagnitudeAtCounterExample = 0.089424775150976243;
    inline constexpr double secondOrderPhaseRadAtCounterExample = -2.7058783687956942;
}// namespace goldens

#endif
