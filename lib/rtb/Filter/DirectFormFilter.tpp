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

#ifndef rtb_Filter_DirectFormFilter_tpp
#define rtb_Filter_DirectFormFilter_tpp

#include <complex>
#include <concepts>
#include <ostream>
#include <vector>

#include "DirectFormFilter.h"

namespace rtb {
    namespace filter {

        template <std::floating_point T>
        DirectFormFilter<T>::DirectFormFilter() :
            tf_({ 1 }, { 1 }),
            x_(tf_.getNumeratorSize(), .0),
            y_(tf_.getDenominatorSize(), .0),
            count_(0),
            n_(tf_.getDenominatorSize()),
            m_(tf_.getNumeratorSize()) { }

        template <std::floating_point T>
        void DirectFormFilter<T>::setTransferFunction(const TransferFunction<T>& tf) {
            tf_ = tf;
            n_ = tf_.getDenominatorSize();
            m_ = tf_.getNumeratorSize();
            y_.resize(n_);
            x_.resize(m_);
            resetState();
        }

        template <std::floating_point T>
        DirectFormFilter<T>::DirectFormFilter(const TransferFunction<T>& tf) :
            tf_(tf),
            x_(tf_.getNumeratorSize(), .0),
            y_(tf_.getDenominatorSize(), .0),
            count_(0),
            n_(tf_.getDenominatorSize()),
            m_(tf_.getNumeratorSize())  { }

        template <std::floating_point T>
        T DirectFormFilter<T>::filter(T value) {

            pushInput(value);
            Complex result{ directCoefficientsProduct() + feedbackCoefficientsProduct() };
            updateOutputState(result);
            return result.real();
        }

        template <std::floating_point T>
        typename DirectFormFilter<T>::Complex DirectFormFilter<T>::directCoefficientsProduct() const {

            Complex result{ 0 };
            for (unsigned k{ 0 }; k < m_; ++k)
                result += x_.at((m_ - k + count_) % m_)*tf_.getNumeratorCoefficient(k);
            return result;
        }

        template <std::floating_point T>
        typename DirectFormFilter<T>::Complex DirectFormFilter<T>::feedbackCoefficientsProduct() const {

            Complex result{ 0 };
            for (unsigned k{ 1 }; k < n_; ++k)
                result += y_.at((n_ - k + count_) % n_)*tf_.getDenominatorCoefficient(k);
            return -result;
        }

        template <std::floating_point T>
        void DirectFormFilter<T>::pushInput(Complex valueX) {

            ++count_;
            x_.at(count_ % m_) = valueX;
            y_.at(count_ % n_) = 0;
        }

        template <std::floating_point T>
        void DirectFormFilter<T>::updateOutputState(Complex valueY) {

            y_.at(count_ % n_) = valueY;
        }

        template <std::floating_point T>
        void DirectFormFilter<T>::resetState() {
            for (auto& element : x_)
                element = 0;
            for (auto& element : y_)
                element = 0;

            count_ = 0;
        }

        template <std::floating_point T>
        std::vector<T> DirectFormFilter<T>::pass(const std::vector<T>& values) {
            resetState();
            std::vector<T> filteredValues;
            for (auto val : values)
                filteredValues.push_back(filter(val));
            return filteredValues;
        }

        template <std::floating_point T>
        std::ostream & operator<< (std::ostream& os, const DirectFormFilter<T>& filter) {
            os << filter.tf_ << std::endl;

            os << "State" << std::endl;
            os << "x: ";
            for (auto e : filter.x_)
                os << e << " ";
            os << std::endl;

            os << "y: ";
            for (auto e : filter.y_)
                os << e << " ";
            os << std::endl;

            return os;
        }
    }// namespace filter
}// namespace rtb

#endif
