#pragma once
#include "flight_sim.hpp"
#include <cstdint>
#include <random>

// Noise levels for a typical low-cost avionics board. Each sensor has white
// noise on every reading, and the IMU also has a constant bias that is drawn
// once per flight.
struct SensorConfig {
    double accelSigma{0.05};      // m/s^2, white noise per reading
    double accelBiasSigma{0.1};   // m/s^2, constant bias drawn once per flight
    double gyroSigma{0.005};      // rad/s
    double gyroBiasSigma{0.002};  // rad/s
    double baroSigma{1.0};        // m (barometric altitude)
    double gpsPosSigmaH{2.0};     // m, horizontal
    double gpsPosSigmaV{3.0};     // m, vertical
    double gpsVelSigma{0.15};     // m/s
};

struct ImuReading {
    Vec3 specificForce;  // what an accelerometer measures, body frame (m/s^2)
    Vec3 gyro;           // angular rate, body frame (rad/s)
};

struct GpsReading {
    Vec3 pos;
    Vec3 vel;
};

class SensorSim {
public:
    SensorSim(const SensorConfig& cfg, std::uint64_t seed) : cfg_(cfg), rng_(seed) {
        accelBias_ = noise3(cfg_.accelBiasSigma);
        gyroBias_ = noise3(cfg_.gyroBiasSigma);
    }

    const Vec3& accelBias() const { return accelBias_; }
    const Vec3& gyroBias() const { return gyroBias_; }

    ImuReading imu(const Sample& truth) {
        // An accelerometer feels everything except gravity: f = a - g.
        const Vec3 fWorld = truth.accel + Vec3{0.0, 0.0, kGravity};
        ImuReading r;
        r.specificForce = truth.att.inverseRotate(fWorld) + accelBias_ + noise3(cfg_.accelSigma);
        r.gyro = truth.omega + gyroBias_ + noise3(cfg_.gyroSigma);
        return r;
    }

    double baroAltitude(const Sample& truth) { return truth.pos.z + gauss(cfg_.baroSigma); }

    GpsReading gps(const Sample& truth) {
        GpsReading g;
        g.pos = truth.pos + Vec3{gauss(cfg_.gpsPosSigmaH), gauss(cfg_.gpsPosSigmaH),
                                 gauss(cfg_.gpsPosSigmaV)};
        g.vel = truth.vel + noise3(cfg_.gpsVelSigma);
        return g;
    }

private:
    double gauss(double sigma) {
        return sigma > 0.0 ? sigma * normal_(rng_) : 0.0;
    }
    Vec3 noise3(double sigma) { return {gauss(sigma), gauss(sigma), gauss(sigma)}; }

    SensorConfig cfg_;
    std::mt19937_64 rng_;
    std::normal_distribution<double> normal_{0.0, 1.0};
    Vec3 accelBias_, gyroBias_;
};

