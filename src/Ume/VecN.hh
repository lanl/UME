/*
  Copyright (c) 2023, Triad National Security, LLC. All rights reserved.

  This is open source software; you can redistribute it and/or modify it under
  the terms of the BSD-3 License. If software is modified to produce derivative
  works, such modified software should be clearly marked, so as not to confuse
  it with the version available from LANL. Full text of the BSD-3 License can be
  found in the LICENSE.md file, and the full assertion of copyright in the
  NOTICE.md file.
*/

/*!
  \file Ume/VecN.hh
*/
#ifndef UME_VECN_HH
#define UME_VECN_HH 1

#include <Kokkos_Core.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <compare>
#include <ostream>
#include <type_traits>
#include <utility>

namespace Ume {

//! Mathematical vector type
template <class T, size_t N> class VecN {
public:
  using val = VecN<T, N>;
  using ref = val &;
  using const_ref = val const &;

public:
  KOKKOS_INLINE_FUNCTION
  constexpr VecN() {
    static_assert(std::is_arithmetic_v<T>, "VecN is only for arithmetic types");
  }
  KOKKOS_INLINE_FUNCTION
  explicit constexpr VecN(T const &val) {
    static_assert(std::is_arithmetic_v<T>, "VecN is only for arithmetic types");
    data_.fill(val);
  }
  KOKKOS_INLINE_FUNCTION
  explicit constexpr VecN(std::array<T, N> &&val) : data_{val} {
    static_assert(std::is_arithmetic_v<T>, "VecN is only for arithmetic types");
  }
  KOKKOS_INLINE_FUNCTION
  constexpr const_ref operator=(T const &v) {
    data_.fill(v);
    return *this;
  }
  /*! NOTE: these subscript through `data()`: std::array::operator[] under
      _GLIBCXX_ASSERTIONS calls std::__glibcxx_assert_fail(), which device
      code cannot. KOKKOS_ASSERT keeps a device-safe bounds check in debug
      builds. */
  KOKKOS_INLINE_FUNCTION
  constexpr T &operator[](size_t const i) {
    KOKKOS_ASSERT(i < N);
    return data_.data()[i];
  }
  KOKKOS_INLINE_FUNCTION
  constexpr T const &operator[](size_t const i) const {
    KOKKOS_ASSERT(i < N);
    return data_.data()[i];
  }
  /*! The arithmetic operators below subscript through `data()` for the same
      reason as operator[] above. Their loops are bounded by N, so no
      KOKKOS_ASSERT is needed. */
  KOKKOS_INLINE_FUNCTION
  constexpr ref operator+=(const_ref rhs) {
    for (size_t i = 0; i < N; ++i)
      data_.data()[i] += rhs.data_.data()[i];
    return *this;
  }
  KOKKOS_INLINE_FUNCTION
  constexpr ref operator+=(T const &rhs) {
    for (size_t i = 0; i < N; ++i)
      data_.data()[i] += rhs;
    return *this;
  }
  KOKKOS_INLINE_FUNCTION
  friend constexpr val operator+(val lhs, const_ref rhs) {
    lhs += rhs;
    return lhs;
  }
  KOKKOS_INLINE_FUNCTION
  friend constexpr val operator+(val lhs, T const &rhs) {
    lhs += rhs;
    return lhs;
  }
  KOKKOS_INLINE_FUNCTION
  constexpr ref operator-=(const_ref rhs) {
    for (size_t i = 0; i < N; ++i)
      data_.data()[i] -= rhs.data_.data()[i];
    return *this;
  }
  KOKKOS_INLINE_FUNCTION
  constexpr ref operator-=(T const &rhs) {
    for (size_t i = 0; i < N; ++i)
      data_.data()[i] -= rhs;
    return *this;
  }
  KOKKOS_INLINE_FUNCTION
  friend constexpr val operator-(val lhs, const_ref rhs) {
    lhs -= rhs;
    return lhs;
  }
  KOKKOS_INLINE_FUNCTION
  friend constexpr val operator-(val lhs, T const &rhs) {
    lhs -= rhs;
    return lhs;
  }
  KOKKOS_INLINE_FUNCTION
  constexpr ref operator*=(const_ref rhs) {
    for (size_t i = 0; i < N; ++i)
      data_.data()[i] *= rhs.data_.data()[i];
    return *this;
  }
  KOKKOS_INLINE_FUNCTION
  constexpr ref operator*=(T const &rhs) {
    for (size_t i = 0; i < N; ++i)
      data_.data()[i] *= rhs;
    return *this;
  }
  KOKKOS_INLINE_FUNCTION
  friend constexpr val operator*(val lhs, const_ref rhs) {
    lhs *= rhs;
    return lhs;
  }
  KOKKOS_INLINE_FUNCTION
  friend constexpr val operator*(val lhs, T const &rhs) {
    lhs *= rhs;
    return lhs;
  }
  KOKKOS_INLINE_FUNCTION
  constexpr ref operator/=(const_ref rhs) {
    for (size_t i = 0; i < N; ++i)
      data_.data()[i] /= rhs.data_.data()[i];
    return *this;
  }
  KOKKOS_INLINE_FUNCTION
  constexpr ref operator/=(T const &rhs) {
    for (size_t i = 0; i < N; ++i)
      data_.data()[i] /= rhs;
    return *this;
  }
  KOKKOS_INLINE_FUNCTION
  friend constexpr val operator/(val lhs, const_ref rhs) {
    lhs /= rhs;
    return lhs;
  }
  KOKKOS_INLINE_FUNCTION
  friend constexpr val operator/(val lhs, T const &rhs) {
    lhs /= rhs;
    return lhs;
  }

  /*! Not defaulted: std::array's operator<=> subscripts with std::array's
      operator[], which operator[] above avoids. */
  KOKKOS_INLINE_FUNCTION
  constexpr std::compare_three_way_result_t<T> operator<=>(
      const_ref rhs) const {
    for (size_t i = 0; i < N; ++i) {
      auto const c = data_.data()[i] <=> rhs.data_.data()[i];
      if (c != 0)
        return c;
    }
    return std::compare_three_way_result_t<T>::equivalent;
  }
  constexpr bool operator==(const_ref rhs) const = default;
  constexpr bool operator==(T const &rhs) const {
    return std::all_of(
        data_.begin(), data_.end(), [&rhs](T const &v) { return v == rhs; });
  }
  constexpr bool operator!=(T const &rhs) const { return !(*this == rhs); }
 
  friend std::ostream &operator<<(std::ostream &os, const_ref vec) {
    char const *delim = "";
    os << '<';
    for (T const &v : vec.data_) {
      os << std::exchange(delim, ", ") << v;
    }
    return os << '>';
  }
  constexpr auto begin() { return data_.begin(); }
  constexpr auto end() { return data_.end(); }
  constexpr auto begin() const { return data_.begin(); }
  constexpr auto end() const { return data_.end(); }
  constexpr auto cbegin() { return data_.cbegin(); }
  constexpr auto cend() { return data_.cend(); }

private:
  std::array<T, N> data_;
};

using Vec3 = VecN<double, 3>;

KOKKOS_INLINE_FUNCTION
constexpr Vec3 crossprod(Vec3 const &a, Vec3 const &b) {
  return Vec3{{a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2],
      a[0] * b[1] - a[1] * b[0]}};
}
KOKKOS_INLINE_FUNCTION
constexpr double dotprod(Vec3 const &a, Vec3 const &b) {
  return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}
KOKKOS_INLINE_FUNCTION
void normalize(Vec3 &a) {
  double const mag = a[0] * a[0] + a[1] * a[1] + a[2] * a[2];
  a /= std::sqrt(mag);
}

KOKKOS_INLINE_FUNCTION
constexpr double vectormag(Vec3 const &a) {
  double const mag = std::sqrt(a[0]*a[0] + a[1]*a[1] + a[2]*a[2]);
  return mag;
}

} // namespace Ume
#endif
