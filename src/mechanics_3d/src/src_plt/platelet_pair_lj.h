#pragma once

#ifdef __CUDACC__
#define PP_INLINE __host__ __device__ inline
#else
#define PP_INLINE inline
#endif

namespace platelet_pair {
// The paper's sigma is the zero of the radial FORCE. The deposited code used
// powf(2,1/6), i.e. an integer zero exponent. The archive mode retains that scale.
PP_INLINE double zero_um(double platelet_radius_um, double adhesion_fraction) {
    const double core = 2.0 * platelet_radius_um * adhesion_fraction;
#ifdef CLOT_ARCHIVED_PAIR_CONTACT
    return core;
#else
    constexpr double sixth_root_of_two = 1.1224620483093729814;
    return core / sixth_root_of_two;
#endif
}

PP_INLINE double energy_nN_um(double platelet_fibrin_force_nN) {
    // Numerical model convention: F_PF^2 times 1 um/nN, not filopodial f0.
    return platelet_fibrin_force_nN * platelet_fibrin_force_nN;
}

// Distinct centers required (the force is singular at zero). Positive = repulsive.
PP_INLINE double radial_nN(double r, double zero, double energy, double cutoff) {
    if (r >= cutoff) return 0.0;
    const double q = zero / r, q2 = q * q, q6 = q2 * q2 * q2;
    return 12.0 * energy * q6 * (q6 - 1.0) / r;
}
}
#undef PP_INLINE
