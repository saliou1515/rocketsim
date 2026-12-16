// Part 2 demo: a 1 kg projectile launched at 100 m/s, 45 degrees, gravity only.
#include "rigid_body.hpp"
#include <cmath>
#include <cstdio>

int main() {
    const double pi = std::acos(-1.0);
    const double speed = 100.0, angle = pi / 4.0;

    State s;
    s.vel = {speed * std::cos(angle), 0.0, speed * std::sin(angle)};

    BodyProps body;
    ForceModel forces = gravityOnly();

    const double dt = 0.001;
    double t = 0.0, apex = 0.0;
    while (s.pos.z >= 0.0) {
        s = rk4Step(t, s, dt, body, forces);
        t += dt;
        if (s.pos.z > apex) apex = s.pos.z;
    }

    const double rangeExact = speed * speed * std::sin(2 * angle) / kGravity;
    const double apexExact = std::pow(speed * std::sin(angle), 2) / (2 * kGravity);
    std::printf("flight time: %.3f s\n", t);
    std::printf("apex:  sim %.3f m   analytic %.3f m\n", apex, apexExact);
    std::printf("range: sim %.3f m   analytic %.3f m\n", s.pos.x, rangeExact);
    return 0;
}

