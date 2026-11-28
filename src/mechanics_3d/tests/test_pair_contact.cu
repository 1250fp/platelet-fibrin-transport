// Exercise the production contact functor, not a copy of its force formula.
#include <cuda_runtime.h>
#include "src_plt/functor_plt_vol_exc.h"
#include <cmath>
#include <cstdio>

__global__ void two_platelets(double r, double* result) {
    unsigned zero = 0, two = 2, ids[] = {0, 1};
    double radius = 1.13, core = 0.9, adhesion = 4., reach = 2.18, fibre_d = .10;
    double x[] = {0., r}, y[] = {0., 0.}, z[] = {0., 0.};
    functor_plt_vol_exc contact(zero, reach, core, adhesion, radius, two, fibre_d, zero, zero,
        nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr,
        nullptr, &zero, &zero, ids, &zero, &two, x, y, z);
    for (unsigned i = 0; i < 2; ++i) {
        auto f = contact(thrust::make_tuple(i, 0u, x[i], 0., 0., 0., 0., 0.));
        result[3*i] = thrust::get<0>(f);
        result[3*i+1] = thrust::get<1>(f);
        result[3*i+2] = thrust::get<2>(f);
    }
}

int main() {
#ifdef CLOT_ARCHIVED_PAIR_CONTACT
    constexpr double zero = 2.034;
#else
    constexpr double zero = 1.81208799269745;
#endif
    if (std::abs(platelet_pair::zero_um(1.13, .9) - zero) > 1e-14 ||
        platelet_pair::energy_nN_um(4.) != 16.) return 1;
    double* device = nullptr;
    if (cudaMalloc(&device, 6 * sizeof(double)) != cudaSuccess) return 2;
    for (double r : {1.8, zero, 1.9, 2.034, 2.1, 2.259, 2.26, 2.27}) {
        two_platelets<<<1,1>>>(r, device);
        double actual[6];
        if (cudaGetLastError() != cudaSuccess ||
            cudaMemcpy(actual, device, sizeof(actual), cudaMemcpyDeviceToHost) != cudaSuccess) return 3;
        const double q = zero / r;
        const double f = r < 2.26 ? 192. * (std::pow(q,12) - std::pow(q,6)) / r : 0.;
        const double expected[] = {-f, 0., 0., f, 0., 0.};
        for (int i = 0; i < 6; ++i) {
            if (!std::isfinite(actual[i]) || std::abs(actual[i] - expected[i]) > 1e-9) {
                std::fprintf(stderr, "r=%g component %d: got %.12g, expected %.12g\n", r, i, actual[i], expected[i]);
                return 4;
            }
        }
    }
    return cudaFree(device) == cudaSuccess ? 0 : 5;
}
