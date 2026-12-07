/*
  Copyright (C) 2021 Skandinaviska Enskilda Banken AB (publ)
  All rights reserved.

  This file is part of ORE, a free-software/open-source library
  for transparent pricing and risk analysis - http://opensourcerisk.org
  ORE is free software: you can redistribute it and/or modify it
  under the terms of the Modified BSD License.  You should have received a
  copy of the license along with this program.
  The license is also available online at <http://opensourcerisk.org>
  This program is distributed on the basis that it will form a useful
  contribution to risk analytics and model standardisation, but WITHOUT
  ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
  FITNESS FOR A PARTICULAR PURPOSE. See the license for more details.
 */

 /*! \file quadraticinterpolation.hpp
     \brief quadratic interpolation between discrete points
 */

 #ifndef quantext_quadratic_interpolation_hpp
 #define quantext_quadratic_interpolation_hpp

 #include <ql/math/interpolation.hpp>
 #include <ql/math/interpolations/cubicinterpolation.hpp>
 #include <vector>

 namespace QuantExt {
 using namespace QuantLib;

     namespace detail {
         template<class I1, class I2> class QuadraticInterpolationImpl;
     }

     //! %Quadratic interpolation between discrete points
     /*! \ingroup interpolations
         \warning See the Interpolation class for information about the
                  required lifetime of the underlying data.
     */
     class QuadraticInterpolation : public Interpolation {
       public:
         /*! \pre the \f$ x \f$ values must be sorted. */
         template <class I1, class I2>
         QuadraticInterpolation(const I1& xBegin, const I1& xEnd,
                                const I2& yBegin,
                                Real x_mul = 1, Real x_offset = 0,
                                Real y_mul = 1, Real y_offset = 0,
                                Size skip = 0) {
             QL_REQUIRE(xEnd - xBegin > 0 && skip < static_cast<Size>(xEnd - xBegin),
                        "not enough points after skipping " << skip << " pillars");
             impl_ = ext::shared_ptr<Interpolation::Impl>(new
                 detail::QuadraticInterpolationImpl<I1,I2>(
                     xBegin + skip, xEnd, yBegin + skip,
                     x_mul, x_offset, y_mul, y_offset));
             impl_->update();
         }
         template <class I1, class I2>
         std::vector<Real> lambdas() const {
             ext::shared_ptr<detail::QuadraticInterpolationImpl<I1,I2> > p =
                 ext::dynamic_pointer_cast<
                     detail::QuadraticInterpolationImpl<I1,I2> >(impl_);
             QL_REQUIRE(p, "unable to cast impl to "
                           "QuadraticInterpolationImpl<I1,I2>");
             return p->lambdas();
         }
     };

     //! %Quadratic-interpolation factory and traits
     /*! \ingroup interpolations */
     class Quadratic {
       public:
         Quadratic(Real x_mul = 1, Real x_offset = 0,
                   Real y_mul = 1, Real y_offset = 0,
                   Size skip = 0)
         : x_mul_(x_mul), x_offset_(x_offset),
           y_mul_(y_mul), y_offset_(y_offset),
           skip_(skip) {}
         template <class I1, class I2>
         Interpolation interpolate(const I1& xBegin, const I1& xEnd,
                                   const I2& yBegin) const {
             return QuadraticInterpolation(
                 xBegin, xEnd, yBegin,
                 x_mul_, x_offset_, y_mul_, y_offset_, skip_);
         }
         template <class I1, class I2>
         QuantLib::ext::shared_ptr<QuadraticInterpolation> interpolatePtr(
             const I1& xBegin, const I1& xEnd,
             const I2& yBegin) const {
             return QuantLib::ext::make_shared<QuadraticInterpolation>(
                 xBegin, xEnd, yBegin,
                 x_mul_, x_offset_, y_mul_, y_offset_, skip_);
         }
         // The spline changes on earlier intervals when a pillar is added.
         static const bool global = true;
         static const Size requiredPoints = 1;
         Real x_mul_;
         Real x_offset_;
         Real y_mul_;
         Real y_offset_;
         Size skip_;
     };

     namespace detail {

         template <class I1, class I2>
         class QuadraticInterpolationImpl
             : public Interpolation::templateImpl<I1,I2> {
           public:
             QuadraticInterpolationImpl(const I1& xBegin, const I1& xEnd,
                                        const I2& yBegin,
                                        Real x_mul = 1,
                                        Real x_offset = 0,
                                        Real y_mul = 1,
                                        Real y_offset = 0)
             : Interpolation::templateImpl<I1,I2>(xBegin, xEnd, yBegin,
                                                  Quadratic::requiredPoints),
               x_mul_(x_mul), x_offset_(x_offset), y_mul_(y_mul), y_offset_(y_offset) {}

             std::vector<Real> lambdas() const {
                 // lambda_0 is the initial slope. The other multipliers are the
                 // jumps in the third derivative, including the jump to a linear tail.
                 const auto& c = spline_->cCoefficients();
                 std::vector<Real> result(c.size() + 1);
                 result.front() = spline_->aCoefficients().front();
                 for (Size i = 1; i < c.size(); ++i)
                     result[i] = 6.0 * (c[i] - c[i-1]);
                 result.back() = -6.0 * c.back();
                 return result;
             }

             void update() override {
                 QL_REQUIRE(x_mul_ > 0.0 && y_mul_ != 0.0, "invalid quadratic interpolation scale");
                 Size n = this->xEnd_ - this->xBegin_;
                 Real first = *this->xBegin_ * x_mul_ + x_offset_;
                 QL_REQUIRE(first >= 0.0, "negative initial transformed abscissa " << first);
                 // The truncated-power representation has an implicit (0,0)
                 // knot in transformed coordinates unless the origin is supplied.
                 Size offset = first > 0.0 ? 1 : 0;
                 QL_REQUIRE(n + offset >= 2, "quadratic interpolation requires a positive-time pillar");
                 x_.resize(n + offset);
                 y_.resize(n + offset);
                 if (offset)
                     x_[0] = y_[0] = 0.0;
                 for (Size i = 0; i < n; ++i) {
                     x_[offset + i] = this->xBegin_[i] * x_mul_ + x_offset_;
                     y_[offset + i] = this->yBegin_[i] * y_mul_ + y_offset_;
                     QL_REQUIRE(i == 0 || x_[offset + i] > x_[offset + i - 1],
                                "quadratic interpolation requires strictly increasing abscissae");
                 }
                 // In the original basis the curvature vanishes at zero.
                 // The constraint sum(lambda_i * x_i) = 0 makes it vanish at
                 // the last knot as well. The unique interpolant is therefore
                 // the natural cubic spline, with a linear right extension.
                 spline_ = ext::make_shared<CubicNaturalSpline>(x_.begin(), x_.end(), y_.begin());
                 lastSlope_ = spline_->derivative(x_.back());
             }

             Real value(Real x) const override {
                 x = x * x_mul_ + x_offset_;
                 Real y = x >= x_.back() ? y_.back() + (x - x_.back()) * lastSlope_ : (*spline_)(x, true);
                 return (y - y_offset_) / y_mul_;
             }
             Real primitive(Real x) const override {
                 QL_FAIL("QuadraticInterpolation primitive is not implemented");
             }
             Real derivative(Real x) const override {
                 x = x * x_mul_ + x_offset_;
                 return (x >= x_.back() ? lastSlope_ : spline_->derivative(x, true)) * x_mul_ / y_mul_;
             }
             Real secondDerivative(Real x) const override {
                 x = x * x_mul_ + x_offset_;
                 return x >= x_.back() ? 0.0 : spline_->secondDerivative(x, true) * x_mul_ * x_mul_ / y_mul_;
             }
           private:
             Real x_mul_, x_offset_, y_mul_, y_offset_;
             std::vector<Real> x_, y_;
             ext::shared_ptr<CubicNaturalSpline> spline_;
             Real lastSlope_;

         };

     }

 }

 #endif
