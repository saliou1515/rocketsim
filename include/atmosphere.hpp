#pragma once
#include <algorithm>
#include <cmath>

// International Standard Atmosphere (ISA), valid from 0 to 20 km.
// Two layers: troposphere (temperature falls linearly) up to 11 km,
// then an isothermal layer.
struct Atmosphere {
    double temperature;   // K
    double pressure;      // Pa
    double density;       // kg/m^3
    double speedOfSound;  // m/s
};

inline Atmosphere isa(double altitude) {
    constexpr double T0 = 288.15;      // sea-level temperature (K)
    constexpr double p0 = 101325.0;    // sea-level pressure (Pa)
    constexpr double L = 0.0065;       // lapse rate (K/m)
    constexpr double R = 287.05287;    // specific gas constant of air (J/(kg*K))
    constexpr double g0 = 9.80665;
    constexpr double gamma = 1.4;
    constexpr double hTrop = 11000.0;  // top of the troposphere (m)

    const double h = std::clamp(altitude, 0.0, 20000.0);
    double T, p;
    if (h <= hTrop) {
        T = T0 - L * h;
        p = p0 * std::pow(T / T0, g0 / (L * R));
    } else {
        const double T11 = T0 - L * hTrop;
        const double p11 = p0 * std::pow(T11 / T0, g0 / (L * R));
        T = T11;
        p = p11 * std::exp(-g0 * (h - hTrop) / (R * T11));
    }
    return {T, p, p / (R * T), std::sqrt(gamma * R * T)};
}
