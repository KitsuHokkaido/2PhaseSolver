#pragma once

#include <cmath>

template<typename T>
struct vec2
{
  T x, y;
  
  vec2() = default;
  ~vec2() = default;
  
  vec2(T x, T y):
    x(x), y(y)
  {}

  vec2(const vec2<T>& other):
    x(other.x), y(other.y)
  {}

  vec2(vec2<T>&& other):
    x(std::move(other.x)), y(std::move(other.y))
  {}

  vec2& operator=(const vec2& other)
  { 
    x = other.x;
    y = other.y;

    return *this;
  }

  template<typename U>
  explicit vec2<T>(const vec2<U>& other):
    x(static_cast<T>(other.x)), y(static_cast<T>(other.y))
  {}

  constexpr T operator*(vec2<T> other) const
  {
    return x*other.x + y*other.y;
  }

  constexpr vec2<T> operator*(T scalar) const
  {
    return vec2<T>(scalar * x, scalar * y);
  }

  vec2<T> operator+(vec2<T> other)
  {
    return vec2<T>(x + other.x, y + other.y);
  }

  constexpr vec2<T> operator-(vec2<T> other) const
  {
    return vec2<T>(x - other.x, y - other.y);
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
};

template<typename T>
vec2<T> operator*(T scalar, const vec2<T>& other)
{
  return other * scalar;
}
