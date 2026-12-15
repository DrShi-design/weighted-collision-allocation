#pragma once
#include <array>
#include <stdexcept>
namespace amrex {
struct RandomEngine {
    std::array<double, 4> values;
    mutable int count = 0;
};
inline double Random(const RandomEngine &e) {
    if (e.count >= 4)
        throw std::runtime_error("Extra random draw outside declared small-angle harness");
    return e.values[e.count++];
}
} // namespace amrex
