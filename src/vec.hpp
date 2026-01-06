#pragma once

#include <cmath>
#include <type_traits>

template<typename T>
concept Arithmetic = std::is_arithmetic_v<T>;

template<Arithmetic T>
struct vec2
{
  T x, y;
  
  vec2() = default;
  ~vec2() = default;
  vec2(const vec2<T>&) = default;
  vec2(vec2<T>&&) = default;
  vec2& operator=(const vec2<T>&) = default;
  vec2& operator=(vec2<T>&&) = default;

  constexpr vec2(T x, T y): x(x), y(y) {}

  template<Arithmetic U>
  explicit vec2<T>(const vec2<U>& other):
    x(static_cast<T>(other.x)), y(static_cast<T>(other.y))
  {}

  constexpr T operator*(const vec2<T>& other) const
  {
    return x*other.x + y*other.y;
  }

  constexpr vec2<T> operator*(const T& scalar) const
  {
    return vec2<T>(scalar * x, scalar * y);
  }

  constexpr vec2<T> operator+(const vec2<T>& other) const
  {
    return vec2<T>(x + other.x, y + other.y);
  }

  constexpr vec2<T> operator-(const vec2<T>& other) const
  {
    return vec2<T>(x - other.x, y - other.y);
  }

  vec2<T>& operator+=(const vec2<T>& other)
  {
    x += other.x;
    y += other.y;

    return *this;
  }

  T length() const
  { 
    return std::sqrt(x*x + y*y);
  }

  vec2<T> normalized() const
  {
    T L = length();
    if (L == 0) return vec2<T>(0, 0);
    return vec2<T>(x/L, y/L); 
  }

  constexpr vec2<T> normal() const
  {
    return vec2<T>(-y, x);
  }

  constexpr T operator^(const vec2<T>& other) const
  {
    return x * other.y - y * other.x;
  }
};

template<Arithmetic T>
vec2<T> operator*(T scalar, const vec2<T>& other)
{
  return other * scalar;
}

template<Arithmetic T>
bool operator==(const vec2<T>& vec1, const vec2<T>& vec2)
{
  return vec1.x == vec2.x && vec1.y == vec2.y;
}

using vec2f = vec2<float>; 
using vec2d = vec2<double>;
using vec2i = vec2<int>;
