#pragma once
#include "estimation.hpp"
#include <algorithm>
#include <cstdint>
#include <random>
#include <vector>

// How much each input varies from flight to flight (1-sigma). A Monte Carlo
// study flies the rocket many times with randomly perturbed inputs and looks
// at the spread of the results.
struct MonteCarloConfig {
    int runs{200};
    std::uint64_t seed{2026};
    double thrustSigma{0.03};       // relative: motor total impulse scatter
    double dryMassSigma{0.05};      // kg
    double cdSigma{0.08};           // relative: drag coefficient uncertainty
    double cpSigma{0.01};           // m: center-of-pressure location error
    double elevationSigmaDeg{1.0};  // launch rail angle error
    double windSigma{2.0};          // m/s per horizontal component
    bool runNavigation{true};       // also run sensors + Kalman filter on each flight
};

struct RunResult {
    // Inputs drawn for this run
    double thrustScale, dryMass, cd, cpFromNose, elevationDeg;
    Vec3 wind;
    // Outputs
    double apogee, apogeeTime;
    double apogeeX, apogeeY;        // where the rocket is (horizontally) at apogee
    double maxSpeed, maxMach, railExitSpeed;
    double maxAlphaDeg;             // worst angle of attack while above 30 m/s
    double staticMarginCal;
    double navRmsPos{0}, navApogeeErr{0};
};

inline std::vector<RunResult> runMonteCarlo(const RocketConfig& nominalRocket, const Motor& nominalMotor,
                                            const FlightConfig& nominalFlight, const MonteCarloConfig& mc) {
    std::mt19937_64 rng(mc.seed);
    std::normal_distribution<double> N(0.0, 1.0);

    std::vector<RunResult> results;
    results.reserve(mc.runs);

    for (int i = 0; i < mc.runs; ++i) {
        RunResult r{};
        RocketConfig rocket = nominalRocket;
        FlightConfig fc = nominalFlight;

        r.thrustScale = std::clamp(1.0 + mc.thrustSigma * N(rng), 0.5, 1.5);
        rocket.dryMass = std::max(0.5, nominalRocket.dryMass + mc.dryMassSigma * N(rng));
        rocket.cd = std::max(0.05, nominalRocket.cd * (1.0 + mc.cdSigma * N(rng)));
        rocket.cpFromNose = nominalRocket.cpFromNose + mc.cpSigma * N(rng);
        fc.elevationDeg = std::min(90.0, nominalFlight.elevationDeg + mc.elevationSigmaDeg * N(rng));
        fc.wind = Vec3{mc.windSigma * N(rng), mc.windSigma * N(rng), 0.0};

        r.dryMass = rocket.dryMass;
        r.cd = rocket.cd;
        r.cpFromNose = rocket.cpFromNose;
        r.elevationDeg = fc.elevationDeg;
        r.wind = fc.wind;
        r.staticMarginCal = rocket.staticMarginCal();

        const Motor motor = nominalMotor.scaled(r.thrustScale);
        const FlightResult flight = simulateFlight(rocket, motor, fc);

        r.apogee = flight.apogee;
        r.apogeeTime = flight.apogeeTime;
        r.apogeeX = flight.log.back().pos.x;
        r.apogeeY = flight.log.back().pos.y;
        r.maxSpeed = flight.maxSpeed;
        r.maxMach = flight.maxMach;
        r.railExitSpeed = flight.railExitSpeed;
        for (const Sample& s : flight.log)
            if (s.vel.norm() > 30.0) r.maxAlphaDeg = std::max(r.maxAlphaDeg, s.alphaDeg);

        if (mc.runNavigation) {
            EstimationOptions opt;
            opt.seed = mc.seed + 1000 + static_cast<std::uint64_t>(i);
            const EstimationResult e = runEstimation(flight, SensorConfig{}, FilterConfig{}, opt);
            r.navRmsPos = e.rmsPosErr;
            r.navApogeeErr = e.estApogee - e.trueApogee;
        }
        results.push_back(r);
    }
    return results;
}

struct Stats {
    double mean{0}, stddev{0}, min{0}, max{0}, p05{0}, p50{0}, p95{0};
};

inline double percentile(const std::vector<double>& sorted, double p) {
    if (sorted.empty()) return 0.0;
    const double idx = p * (sorted.size() - 1);
    const size_t lo = static_cast<size_t>(std::floor(idx));
    const size_t hi = static_cast<size_t>(std::ceil(idx));
    return sorted[lo] + (sorted[hi] - sorted[lo]) * (idx - lo);
}

inline Stats computeStats(std::vector<double> v) {
    Stats s;
    if (v.empty()) return s;
    std::sort(v.begin(), v.end());
    double sum = 0;
    for (double x : v) sum += x;
    s.mean = sum / v.size();
    double ss = 0;
    for (double x : v) ss += (x - s.mean) * (x - s.mean);
    s.stddev = v.size() > 1 ? std::sqrt(ss / (v.size() - 1)) : 0.0;  // sample standard deviation
    s.min = v.front();
    s.max = v.back();
    s.p05 = percentile(v, 0.05);
    s.p50 = percentile(v, 0.50);
    s.p95 = percentile(v, 0.95);
    return s;
}

// Pull one column out of the results.
template <typename Getter>
std::vector<double> column(const std::vector<RunResult>& runs, Getter get) {
    std::vector<double> v;
    v.reserve(runs.size());
    for (const RunResult& r : runs) v.push_back(get(r));
    return v;
}
