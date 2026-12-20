#pragma once
#include "matrix.hpp"
#include "rigid_body.hpp"
#include <cmath>

// Tuning for the navigation filter. These are what the FILTER believes about
// the sensors, and they don't have to match the true noise exactly.
struct FilterConfig {
    double accelNoise{0.3};     // m/s^2, process noise: sensor noise + modelling error
    double biasWalk{1e-4};      // (m/s^2)^2 per second: how fast accel bias may drift
    double baroSigma{1.0};      // m
    double gpsPosSigmaH{2.0};   // m
    double gpsPosSigmaV{3.0};   // m
    double gpsVelSigma{0.15};   // m/s
    double initPosSigma{1.0};   // m
    double initVelSigma{0.1};   // m/s
    double initBiasSigma{0.2};  // m/s^2
};

// Propagate an attitude estimate with a gyro reading (strapdown integration).
inline Quat propagateAttitude(const Quat& q, const Vec3& omegaBody, double dt) {
    const double angle = omegaBody.norm() * dt;
    if (angle < 1e-12) return q;
    return (q * Quat::fromAxisAngle(omegaBody, angle)).normalized();
}

// Linear Kalman filter with 9 states:
//   x = [ position (3), velocity (3), accelerometer bias (3) ]
// The accelerometer drives the prediction step. The attitude estimate is taken
// as given: it rotates the body-frame accelerometer reading into the world frame.
// Measurements (barometer, GPS) are applied one scalar at a time, which avoids
// ever inverting a matrix.
class NavFilter {
public:
    static constexpr int N = 9;

    NavFilter(const FilterConfig& cfg, const Vec3& pos0, const Vec3& vel0) : cfg_(cfg) {
        x_(0, 0) = pos0.x; x_(1, 0) = pos0.y; x_(2, 0) = pos0.z;
        x_(3, 0) = vel0.x; x_(4, 0) = vel0.y; x_(5, 0) = vel0.z;
        for (int i = 0; i < 3; ++i) {
            P_(i, i) = cfg.initPosSigma * cfg.initPosSigma;
            P_(3 + i, 3 + i) = cfg.initVelSigma * cfg.initVelSigma;
            P_(6 + i, 6 + i) = cfg.initBiasSigma * cfg.initBiasSigma;
        }
    }

    // Advance the estimate by dt using a specific-force reading (body frame)
    // and the current attitude estimate.
    void predict(const Vec3& specificForceBody, const Quat& attEst, double dt) {
        const Mat3 R = attEst.toMatrix();
        const Vec3 aNoBias = attEst.rotate(specificForceBody) + Vec3{0.0, 0.0, -kGravity};
        const Vec3 bias = this->bias();
        const Vec3 a = aNoBias - R * bias;  // bias-corrected world acceleration

        const Vec3 p = pos(), v = vel();
        const Vec3 pNew = p + v * dt + a * (0.5 * dt * dt);
        const Vec3 vNew = v + a * dt;
        x_(0, 0) = pNew.x; x_(1, 0) = pNew.y; x_(2, 0) = pNew.z;
        x_(3, 0) = vNew.x; x_(4, 0) = vNew.y; x_(5, 0) = vNew.z;

        // State transition: p += v*dt - 0.5*dt^2*R*b, v += -dt*R*b
        Matrix<N, N> Phi = Matrix<N, N>::identity();
        for (int i = 0; i < 3; ++i) {
            Phi(i, 3 + i) = dt;
            for (int j = 0; j < 3; ++j) {
                Phi(i, 6 + j) = -0.5 * dt * dt * R.m[i][j];
                Phi(3 + i, 6 + j) = -dt * R.m[i][j];
            }
        }

        // Process noise: white acceleration noise on each axis, plus a slow bias random walk.
        Matrix<N, N> Q;
        const double s2 = cfg_.accelNoise * cfg_.accelNoise;
        for (int i = 0; i < 3; ++i) {
            Q(i, i) = s2 * dt * dt * dt * dt / 4.0;
            Q(i, 3 + i) = Q(3 + i, i) = s2 * dt * dt * dt / 2.0;
            Q(3 + i, 3 + i) = s2 * dt * dt;
            Q(6 + i, 6 + i) = cfg_.biasWalk * dt;
        }

        P_ = Phi * P_ * Phi.transpose() + Q;
    }

    // Measure one state component directly: z = x[idx] + noise(sigma).
    void updateScalar(int idx, double z, double sigma) {
        const double r = sigma * sigma;
        const double S = P_(idx, idx) + r;      // innovation variance (H = e_idx)
        const double innovation = z - x_(idx, 0);

        Matrix<N, 1> K;                          // Kalman gain
        for (int i = 0; i < N; ++i) K(i, 0) = P_(i, idx) / S;

        for (int i = 0; i < N; ++i) x_(i, 0) += K(i, 0) * innovation;

        // Joseph form keeps P symmetric and positive: P = (I-KH) P (I-KH)^T + K r K^T
        Matrix<N, N> IKH = Matrix<N, N>::identity();
        for (int i = 0; i < N; ++i) IKH(i, idx) -= K(i, 0);
        P_ = IKH * P_ * IKH.transpose() + (K * K.transpose()) * r;
    }

    void updateBaro(double altitude) { updateScalar(2, altitude, cfg_.baroSigma); }

    void updateGps(const Vec3& pos, const Vec3& vel) {
        updateScalar(0, pos.x, cfg_.gpsPosSigmaH);
        updateScalar(1, pos.y, cfg_.gpsPosSigmaH);
        updateScalar(2, pos.z, cfg_.gpsPosSigmaV);
        updateScalar(3, vel.x, cfg_.gpsVelSigma);
        updateScalar(4, vel.y, cfg_.gpsVelSigma);
        updateScalar(5, vel.z, cfg_.gpsVelSigma);
    }

    Vec3 pos() const { return {x_(0, 0), x_(1, 0), x_(2, 0)}; }
    Vec3 vel() const { return {x_(3, 0), x_(4, 0), x_(5, 0)}; }
    Vec3 bias() const { return {x_(6, 0), x_(7, 0), x_(8, 0)}; }
    double sigma(int i) const { return std::sqrt(P_(i, i)); }
    double variance(int i) const { return P_(i, i); }
    double state(int i) const { return x_(i, 0); }

private:
    FilterConfig cfg_;
    Matrix<N, 1> x_;
    Matrix<N, N> P_;
};
