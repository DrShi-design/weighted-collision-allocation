#pragma once
namespace PhysConst {
template <class T> constexpr T inv_c2_v = T(1) / (T(299792458.) * T(299792458.));
inline double epsilon_0 = 8.8541878188e-12;
constexpr double hbar = 1.054571817e-34;
} // namespace PhysConst
namespace MathConst {
constexpr double pi = 3.1415926535897932384626433832795;
}
