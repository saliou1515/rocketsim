#pragma once
#include "kalman.hpp"
#include "sensors.hpp"
#include <vector>

struct EstimationOptions {
    std::uint64_t seed{1};
    bool useAiding{true};        // false = pure dead reckoning (IMU only)
    double initAttErrDeg{0.3};   // how wrong the starting attitude is
    int baroEvery{4};            // every 4th IMU sample -> 25 Hz
    int gpsEvery{20};            // every 20th IMU sample -> 5 Hz
};

struct EstimateSample {
    double t;
    Vec3 truePos, trueVel;
    Vec3 estPos, estVel, estBias;
    Vec3 posSigma;        // filter's own 1-sigma uncertainty
    double attErrDeg;     // attitude estimate error
};

struct EstimationResult {
    std::vector<EstimateSample> log;
    double rmsPosErr{0}, rmsVelErr{0}, maxPosErr{0};
    double fractionWithin3Sigma{0};   // consistency check
    double trueApogee{0}, estApogee{0};
};

// Replays a truth flight through simulated sensors and the navigation filter.
inline EstimationResult runEstimation(const FlightResult& flight, const SensorConfig& sensorCfg,
                                      const FilterConfig& filterCfg, const EstimationOptions& opt) {
    EstimationResult out;
    const std::vector<Sample>& L = flight.log;
    if (L.size() < 2) return out;

    SensorSim sensors(sensorCfg, opt.seed);

    // Starting attitude estimate = truth + a small random error (we never know it perfectly).
    std::mt19937_64 attRng(opt.seed + 12345);
    std::normal_distribution<double> nd(0.0, 1.0);
    const double e = opt.initAttErrDeg * std::acos(-1.0) / 180.0;
    Vec3 errAxis{nd(attRng), nd(attRng), nd(attRng)};
    Quat attEst = (L[0].att * Quat::fromAxisAngle(errAxis, e)).normalized();

    NavFilter kf(filterCfg, L[0].pos, Vec3{});
    ImuReading prevImu = sensors.imu(L[0]);

    double sumP2 = 0, sumV2 = 0;
    long within = 0;

    for (size_t k = 0; k < L.size(); ++k) {
        if (k > 0) {
            const double dt = L[k].t - L[k - 1].t;
            const ImuReading imu = sensors.imu(L[k]);
            attEst = propagateAttitude(attEst, (imu.gyro + prevImu.gyro) * 0.5, dt);
            kf.predict(imu.specificForce, attEst, dt);
            prevImu = imu;

            if (opt.useAiding) {
                if (k % static_cast<size_t>(opt.baroEvery) == 0)
                    kf.updateBaro(sensors.baroAltitude(L[k]));
                if (k % static_cast<size_t>(opt.gpsEvery) == 0) {
                    const GpsReading g = sensors.gps(L[k]);
                    kf.updateGps(g.pos, g.vel);
                }
            }
        }

        EstimateSample s;
        s.t = L[k].t;
        s.truePos = L[k].pos;
        s.trueVel = L[k].vel;
        s.estPos = kf.pos();
        s.estVel = kf.vel();
        s.estBias = kf.bias();
        s.posSigma = {kf.sigma(0), kf.sigma(1), kf.sigma(2)};

        // Attitude error = angle of the rotation between estimated and true attitude.
        const Quat dq = L[k].att.conjugate() * attEst;
        s.attErrDeg = 2.0 * std::acos(std::min(1.0, std::fabs(dq.w))) * 180.0 / std::acos(-1.0);

        const Vec3 pe = s.estPos - s.truePos;
        const Vec3 ve = s.estVel - s.trueVel;
        sumP2 += dot(pe, pe);
        sumV2 += dot(ve, ve);
        out.maxPosErr = std::max(out.maxPosErr, pe.norm());
        if (std::fabs(pe.x) < 3 * s.posSigma.x && std::fabs(pe.y) < 3 * s.posSigma.y &&
            std::fabs(pe.z) < 3 * s.posSigma.z)
            ++within;
        out.trueApogee = std::max(out.trueApogee, s.truePos.z);
        out.estApogee = std::max(out.estApogee, s.estPos.z);
        out.log.push_back(s);
    }

    const double n = static_cast<double>(L.size());
    out.rmsPosErr = std::sqrt(sumP2 / n);
    out.rmsVelErr = std::sqrt(sumV2 / n);
    out.fractionWithin3Sigma = within / n;
    return out;
}
