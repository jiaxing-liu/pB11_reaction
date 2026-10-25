#include "pb11_c.h"
#include "pb11_source.h"
#include <cstdio>

int main() {
    double rate = 0.0;
    int status = pb11_c_reactivity_integral(100.0, &rate);
    if (status != PB11_STATUS_OK) return status;

    pb11_instant_source_v1 source{};
    status = pb11_c_instant_thermal_source(
        100.0 * 1.602176634e-16,  // kT in J
        1.0e20, 2.0e19,          // np, nB in m^-3
        0.3, PB11_REACTIVITY_INTEGRAL, &source);
    if (status != PB11_STATUS_OK) return status;

    std::printf("K = %.8e m^3/s\n", rate);
    std::printf("R = %.8e m^-3 s^-1\n", source.reaction_rate_m3_s);
    std::printf("P = %.8e W/m^3\n", source.fusion_power_W_m3);
    return 0;
}
