#pragma once
#include "rocket.hpp"
#include <cmath>
#include <vector>

struct FlightConfig {
    double elevationDeg{85.0};   // launch rail angle above horizontal
    double azimuthDeg{0.0};      // 0 = toward +x (east), 90 = toward +y (north)
    double railLength{3.0};      // m
    double dt{0.001};            // integration step, s
    double logInterval{0.01};    // s between logged samples
    double maxTime{300.0};       // s
    Vec3 wind{};                 // constant wind velocity, world frame (m/s)
};

struct Sample {
    double t;
    Vec3 pos, vel;
    double mass, thrust, mach, alphaDeg;
    Quat att;      // true attitude (body -> world)
    Vec3 omega;    // true angular velocity (body frame)
    Vec3 accel;    // average world-frame acceleration over the last log interval
};

struct FlightResult {
    std::vector<Sample> log;
    double apogee{0}, apogeeTime{0};
    double maxSpeed{0}, maxMach{0};
    double railExitSpeed{0};
    double burnoutTime{0}, burnoutAltitude{0}, burnoutSpeed{0}, burnoutVz{0};
};

// Simulates from the pad to apogee. Recovery is not modelled: we stop at apogee.
inline FlightResult simulateFlight(const RocketConfig& cfg, const Motor& motor,
                                   const FlightConfig& fc) {
    const double pi = std::acos(-1.0);
    const double elev = fc.elevationDeg * pi / 180.0;
    const double azim = fc.azimuthDeg * pi / 180.0;

    // Point the body x-axis up the rail.
    const Quat launchAtt = Quat::fromAxisAngle({0, 0, 1}, azim) *
                           Quat::fromAxisAngle({0, 1, 0}, -elev);
    const Vec3 railAxis = launchAtt.rotate({1, 0, 0});

    State s;
    s.att = launchAtt;

    const ForceModel forces = makeForceModel(cfg, motor, fc.wind);
    FlightResult res;
    bool onRail = true, burnoutDone = false;
    double t = 0.0;
    long step = 0;
    Vec3 velAtLastLog{};
    const long logEvery = std::max(1L, std::lround(fc.logInterval / fc.dt));

    while (t < fc.maxTime) {
        const BodyProps body = massProps(cfg, motor, t);
        s = rk4Step(t, s, fc.dt, body, forces);
        t += fc.dt;
        ++step;

        // Launch rail: only motion along the rail is allowed, and the rocket
        // can't slide backwards down it.
        if (onRail) {
            const double along = std::max(0.0, dot(s.pos, railAxis));
            s.pos = railAxis * along;
            s.vel = railAxis * std::max(0.0, dot(s.vel, railAxis));
            s.att = launchAtt;
            s.omega = Vec3{};
            if (along >= fc.railLength) {
                onRail = false;
                res.railExitSpeed = s.vel.norm();
            }
        }

        const Vec3 vAir = s.vel - fc.wind;
        const double speed = s.vel.norm();
        const double mach = vAir.norm() / isa(s.pos.z).speedOfSound;
        res.maxSpeed = std::max(res.maxSpeed, speed);
        res.maxMach = std::max(res.maxMach, mach);
        if (s.pos.z > res.apogee) {
            res.apogee = s.pos.z;
            res.apogeeTime = t;
        }
        if (!burnoutDone && t >= motor.burnTime()) {
            burnoutDone = true;
            res.burnoutTime = t;
            res.burnoutAltitude = s.pos.z;
            res.burnoutSpeed = speed;
            res.burnoutVz = s.vel.z;
        }

        if (step % logEvery == 0) {
            double alpha = 0.0;
            if (vAir.norm() > 0.5) {
                const double c = dot(s.att.rotate({1, 0, 0}), vAir.normalized());
                alpha = std::acos(std::clamp(c, -1.0, 1.0)) * 180.0 / pi;
            }
            const Vec3 accel = (s.vel - velAtLastLog) / (logEvery * fc.dt);
            velAtLastLog = s.vel;
            res.log.push_back({t, s.pos, s.vel, body.mass, motor.thrust(t), mach, alpha,
                               s.att, s.omega, accel});
        }

        if (t > motor.burnTime() && s.vel.z < 0.0) break;  // passed apogee
    }
    return res;
}
