#include "estimation.hpp"
#include <cmath>
#include <cstdio>

static int failures = 0;
static void check(bool ok, const char* name) {
    std::printf("[%s] %s\n", ok ? "PASS" : "FAIL", name);
    if (!ok) ++failures;
}
static bool near(double a, double b, double tol) { return std::fabs(a - b) < tol; }

int main() {
    // ---- Matrix ----
    {
        Matrix<2, 3> A;
        A(0, 0) = 1; A(0, 1) = 2; A(0, 2) = 3;
        A(1, 0) = 4; A(1, 1) = 5; A(1, 2) = 6;
        Matrix<3, 2> B = A.transpose();
        Matrix<2, 2> C = A * B;  // [[14, 32], [32, 77]]
        check(near(C(0, 0), 14, 1e-12) && near(C(0, 1), 32, 1e-12) && near(C(1, 1), 77, 1e-12),
              "matrix: multiply and transpose");
    }

    // ---- Gyro integration ----
    {
        const double pi = std::acos(-1.0);
        Quat q;
        for (int i = 0; i < 1000; ++i) q = propagateAttitude(q, Vec3{0, 0, pi / 2.0}, 0.001);
        Vec3 v = q.rotate({1, 0, 0});  // 90 degrees about z in 1 s
        check(near(v.x, 0.0, 1e-9) && near(v.y, 1.0, 1e-9), "attitude: constant gyro rate integrates correctly");
    }

    // ---- Scalar Kalman update against the textbook answer ----
    {
        FilterConfig cfg;
        cfg.initPosSigma = 2.0;  // prior variance 4
        NavFilter kf(cfg, Vec3{}, Vec3{});
        kf.updateScalar(0, 10.0, 1.0);  // measurement variance 1, prior mean 0
        // Gain = 4/(4+1) = 0.8, so estimate = 8 and variance = 0.8
        check(near(kf.state(0), 8.0, 1e-12), "kalman: update moves estimate by the Kalman gain");
        check(near(kf.variance(0), 0.8, 1e-12), "kalman: update shrinks variance to 1/(1/4+1/1)");
    }

    // ---- Prediction with a perfect IMU: constant thrust, no bias ----
    {
        FilterConfig cfg;
        NavFilter kf(cfg, Vec3{}, Vec3{});
        // Body axis = world z, specific force = g + 2 (so net upward acceleration = 2 m/s^2)
        for (int i = 0; i < 1000; ++i) kf.predict(Vec3{0, 0, kGravity + 2.0}, Quat{}, 0.001);
        check(near(kf.vel().z, 2.0, 1e-9) && near(kf.pos().z, 1.0, 1e-9),
              "kalman: predict integrates acceleration (v = a*t, p = a*t^2/2)");
        check(kf.sigma(2) > cfg.initPosSigma, "kalman: uncertainty grows during prediction");
    }

    // ---- Full-flight tests ----
    RocketConfig rocket;
    Motor motor = sampleMotor();
    FlightConfig fc;
    FlightResult flight = simulateFlight(rocket, motor, fc);

    // Perfect sensors and a perfect starting attitude: the filter should follow the truth.
    {
        SensorConfig perfect{0, 0, 0, 0, 0, 0, 0, 0};
        EstimationOptions opt;
        opt.initAttErrDeg = 0.0;
        EstimationResult r = runEstimation(flight, perfect, FilterConfig{}, opt);
        std::printf("       noise-free: rms pos %.3f m, rms vel %.3f m/s\n", r.rmsPosErr, r.rmsVelErr);
        check(r.rmsPosErr < 0.5 && r.rmsVelErr < 0.5, "estimation: noise-free sensors track the truth");
    }

    // Realistic sensors, several random seeds.
    {
        SensorConfig sensors;
        FilterConfig filter;
        double worstPos = 0, worstVel = 0, worstApogee = 0, minConsistency = 1.0;
        bool alwaysBeatsDeadReckoning = true;
        double sumKf = 0, sumDr = 0;
        const int seeds = 10;
        for (int s = 1; s <= seeds; ++s) {
            EstimationOptions opt;
            opt.seed = s;
            EstimationResult kf = runEstimation(flight, sensors, filter, opt);
            opt.useAiding = false;
            EstimationResult dr = runEstimation(flight, sensors, filter, opt);
            worstPos = std::max(worstPos, kf.rmsPosErr);
            worstVel = std::max(worstVel, kf.rmsVelErr);
            worstApogee = std::max(worstApogee, std::fabs(kf.estApogee - kf.trueApogee));
            minConsistency = std::min(minConsistency, kf.fractionWithin3Sigma);
            if (kf.rmsPosErr > 0.5 * dr.rmsPosErr) alwaysBeatsDeadReckoning = false;
            sumKf += kf.rmsPosErr;
            sumDr += dr.rmsPosErr;
        }
        std::printf("       over %d seeds: worst rms pos %.2f m, worst rms vel %.2f m/s, worst apogee error %.2f m\n",
                    seeds, worstPos, worstVel, worstApogee);
        std::printf("       mean rms pos: filter %.2f m vs dead reckoning %.2f m; min 3-sigma coverage %.0f%%\n",
                    sumKf / seeds, sumDr / seeds, 100.0 * minConsistency);
        check(worstPos < 2.0, "estimation: position error stays small (rms < 2 m)");
        check(worstVel < 0.6, "estimation: velocity error stays small (rms < 0.6 m/s)");
        check(worstApogee < 2.0, "estimation: apogee estimate within 2 m");
        check(alwaysBeatsDeadReckoning, "estimation: filter at least 2x better than IMU-only dead reckoning");
        check(minConsistency > 0.85, "estimation: errors are consistent with the filter's own uncertainty");
    }

    std::printf("%s\n", failures == 0 ? "All tests passed." : "Some tests FAILED.");
    return failures == 0 ? 0 : 1;
}
