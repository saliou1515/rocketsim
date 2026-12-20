#pragma once
#include "atmosphere.hpp"
#include "motor.hpp"
#include "rigid_body.hpp"
#include <cmath>

struct RocketConfig {
    double dryMass{3.0};        // kg, everything except propellant
    double diameter{0.08};      // m
    double length{1.6};         // m
    double cd{0.5};             // axial drag coefficient (constant for now)
    double cnAlpha{12.0};       // normal-force slope, per radian
    double cgFromNose{1.0};     // m (held constant; real CG moves as propellant burns)
    double cpFromNose{1.2};     // m, center of pressure

    double refArea() const { return std::acos(-1.0) * diameter * diameter / 4.0; }
    // How far the CP sits behind the CG, in body diameters. Must be > 0 to be stable.
    double staticMarginCal() const { return (cpFromNose - cgFromNose) / diameter; }
};

// Mass and inertia at time t. Inertia treats the rocket as a solid cylinder.
inline BodyProps massProps(const RocketConfig& cfg, const Motor& motor, double t) {
    BodyProps b;
    b.mass = cfg.dryMass + motor.propellantRemaining(t);
    const double r = cfg.diameter / 2.0;
    const double Ixx = 0.5 * b.mass * r * r;
    const double Iyy = b.mass * (3.0 * r * r + cfg.length * cfg.length) / 12.0;
    b.inertia = Mat3::diag(Ixx, Iyy, Iyy);
    return b;
}

// Aerodynamic force and torque in the BODY frame.
//   Axial drag acts along the body axis.
//   Normal force acts at the center of pressure and is proportional to the
//   sideways airflow there. Using the flow speed AT the CP (which includes the
//   rocket's own rotation) gives pitch damping automatically.
inline void aeroForces(const RocketConfig& cfg, const Atmosphere& atm, const State& s,
                       const Vec3& windWorld, Vec3& F, Vec3& T) {
    F = Vec3{};
    T = Vec3{};

    const Vec3 vrel = s.att.inverseRotate(s.vel - windWorld);  // airflow velocity, body frame
    const double V = vrel.norm();
    if (V < 0.5) return;  // no meaningful aerodynamics at near-zero airspeed

    const double q = 0.5 * atm.density * V * V;  // dynamic pressure
    const double A = cfg.refArea();
    const double d = cfg.cpFromNose - cfg.cgFromNose;
    const Vec3 rCp{-d, 0.0, 0.0};                // CP relative to CG (aft of it)

    const Vec3 vCp = vrel + cross(s.omega, rCp);  // local flow velocity at the CP
    const Vec3 lateral{0.0, vCp.y, vCp.z};

    const Vec3 drag{-q * A * cfg.cd * (vrel.x / V), 0.0, 0.0};
    const Vec3 normal = lateral * (-q * A * cfg.cnAlpha / V);

    F = drag + normal;
    T = cross(rCp, normal);
}

// Everything acting on the rocket: thrust + aerodynamics + gravity.
inline ForceModel makeForceModel(const RocketConfig& cfg, const Motor& motor,
                                 const Vec3& windWorld = Vec3{}) {
    return [cfg, motor, windWorld](double t, const State& s, const BodyProps& body,
                                   Vec3& F, Vec3& T) {
        Vec3 Fb, Tb;
        aeroForces(cfg, isa(s.pos.z), s, windWorld, Fb, Tb);
        Fb.x += motor.thrust(t);  // thrust along the body axis, through the CG

        F = s.att.rotate(Fb) + Vec3{0.0, 0.0, -kGravity * body.mass};
        T = Tb;
    };
}
