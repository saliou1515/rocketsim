#pragma once
#include "vec3.hpp"
#include "mat3.hpp"
#include "quat.hpp"
#include <functional>

// Conventions used everywhere in this project:
//   World frame: x = east, y = north, z = up (flat Earth, launch pad at origin).
//   Body frame:  x = along the rocket's axis (nose direction), y/z = lateral.
//   Quat attitude rotates BODY -> WORLD.
//   omega is the angular velocity expressed in the BODY frame (rad/s).

struct State {
    Vec3 pos;      // position in world frame (m)
    Vec3 vel;      // velocity in world frame (m/s)
    Quat att;      // body -> world attitude
    Vec3 omega;    // angular velocity in body frame (rad/s)
};

// Mass properties of the vehicle. Constant for now; Part 3 will make these
// change as the motor burns propellant.
struct BodyProps {
    double mass{1.0};                 // kg
    Mat3 inertia{Mat3::identity()};   // kg*m^2, about the center of mass, body frame
};

// A force model fills in the total force (world frame, N) and total torque
// (body frame, N*m) acting on the vehicle at time t.
using ForceModel = std::function<void(double t, const State&, const BodyProps&,
                                      Vec3& forceWorld, Vec3& torqueBody)>;

constexpr double kGravity = 9.80665;  // m/s^2

// Time derivative of the state.
struct Deriv {
    Vec3 dpos;
    Vec3 dvel;
    Quat datt;
    Vec3 domega;
};

inline Deriv derivative(double t, const State& s, const BodyProps& body,
                        const ForceModel& forces) {
    Vec3 F, T;
    forces(t, s, body, F, T);

    Deriv d;
    d.dpos = s.vel;
    d.dvel = F / body.mass;

    // q_dot = 0.5 * q (x) (0, omega_body)
    d.datt = (s.att * Quat{0.0, s.omega.x, s.omega.y, s.omega.z}) * 0.5;

    // Euler's rotation equation: I*omega_dot = T - omega x (I*omega)
    Vec3 Iw = body.inertia * s.omega;
    d.domega = body.inertia.inverse() * (T - cross(s.omega, Iw));
    return d;
}

// s + h * d
inline State advance(const State& s, const Deriv& d, double h) {
    State r;
    r.pos = s.pos + d.dpos * h;
    r.vel = s.vel + d.dvel * h;
    r.att = s.att + d.datt * h;
    r.omega = s.omega + d.domega * h;
    return r;
}

// One classical 4th-order Runge-Kutta step.
inline State rk4Step(double t, const State& s, double dt, const BodyProps& body,
                     const ForceModel& forces) {
    Deriv k1 = derivative(t, s, body, forces);
    Deriv k2 = derivative(t + 0.5 * dt, advance(s, k1, 0.5 * dt), body, forces);
    Deriv k3 = derivative(t + 0.5 * dt, advance(s, k2, 0.5 * dt), body, forces);
    Deriv k4 = derivative(t + dt, advance(s, k3, dt), body, forces);

    State r;
    r.pos = s.pos + (k1.dpos + 2.0 * k2.dpos + 2.0 * k3.dpos + k4.dpos) * (dt / 6.0);
    r.vel = s.vel + (k1.dvel + 2.0 * k2.dvel + 2.0 * k3.dvel + k4.dvel) * (dt / 6.0);
    r.att = s.att + (k1.datt + k2.datt * 2.0 + k3.datt * 2.0 + k4.datt) * (dt / 6.0);
    r.omega = s.omega + (k1.domega + 2.0 * k2.domega + 2.0 * k3.domega + k4.domega) * (dt / 6.0);

    // Integration drifts the quaternion off unit length; fix it every step.
    r.att = r.att.normalized();
    return r;
}

// The simplest force model: gravity only.
inline ForceModel gravityOnly() {
    return [](double, const State&, const BodyProps& body, Vec3& F, Vec3& T) {
        F = Vec3{0, 0, -kGravity * body.mass};
        T = Vec3{};
    };
}
