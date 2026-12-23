#ifndef GUARD_validate_h
#define GUARD_validate_h

#include <stdexcept>
#include "indices.hpp"

// Throw std::invalid_argument (a ValueError in Python) if an argument is invalid.
// Arguments coming from Python must be checked before they are used as an index or a size:
// Eigen's assertions and out-of-bounds accesses take down the whole Python process.
inline void require(bool condition, const char* message) {
    if (!condition)
        throw std::invalid_argument(message);
}

// rmax must equal lmax*(lmax + 2) for an integer lmax
inline void require_rmax(int rmax, const char* message) {
    require(lmax_to_rmax(rmax_to_lmax(rmax)) == rmax, message);
}

// expansion coefficients of one particle: 2 polarizations of rmax modes
inline void require_mode_size(int size, const char* message) {
    require(size % 2 == 0, message);
    require_rmax(size/2, message);
}

// order and degree of a vector spherical harmonic
inline void require_vsh_mode(int n, int m) {
    require(n >= 1 && m >= -n && m <= n, "VSH modes must satisfy n >= 1 and |m| <= n");
}

#endif
