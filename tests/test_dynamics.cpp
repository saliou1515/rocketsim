#include "rigid_body.hpp"
#include <cmath>
#include <cstdio>

static int failures = 0;
static void check(bool ok, const char* name) {
    std::printf("[%s] %s\n", ok ? "PASS" : "FAIL", name);
    if (!ok) ++failures;
}
static bool near(double a, double b, double tol) { return std::fabs(a - b) < tol; }

static State run(State s, const BodyProps& body, const ForceModel& f, double T, double dt) {
    int n = static_cast<int>(std::lround(T / dt));
    double t = 0.0;
    for (int i = 0; i < n; ++i) {
        s = rk4Step(t, s, dt, body, f);
        t += dt;
    }
    return s;
}

int main() {
    // 1. Free fall matches the closed-form solution.
    {
        State s;
        s.pos = {0, 0, 100};
        s.vel = {10, 0, 20};
        BodyProps body;
        body.mass = 2.5;
        State e = run(s, body, gravityOnly(), 3.0, 0.01);
        double z = 100 + 20 * 3.0 - 0.5 * kGravity * 9.0;
        check(near(e.pos.x, 30.0, 1e-9) && near(e.pos.z, z, 1e-9), "free fall matches analytic solution");
        check(near(e.vel.z, 20 - kGravity * 3.0, 1e-9), "free fall velocity matches analytic solution");
    }

    // 2. Spinning about a principal axis with no torque: constant rate, angle = omega*t.
    {
        State s;
        s.omega = {0, 0, 2.0};
        BodyProps body;
        body.inertia = Mat3::diag(1.0, 2.0, 3.0);
        ForceModel none = [](double, const State&, const BodyProps&, Vec3& F, Vec3& T) {
            F = Vec3{}; T = Vec3{};
        };
        State e = run(s, body, none, 1.0, 0.001);
        Vec3 xw = e.att.rotate({1, 0, 0});
        check(near(xw.x, std::cos(2.0), 1e-6) && near(xw.y, std::sin(2.0), 1e-6),
              "principal-axis spin: attitude matches omega*t");
    }

    // 3. Tumbling asymmetric body, no torque: angular momentum and energy are conserved.
    {
        State s;
        s.omega = {1.0, 0.1, 0.5};
        BodyProps body;
        body.inertia = Mat3::diag(1.0, 2.0, 3.0);
        ForceModel none = [](double, const State&, const BodyProps&, Vec3& F, Vec3& T) {
            F = Vec3{}; T = Vec3{};
        };
        Vec3 L0 = s.att.rotate(body.inertia * s.omega);
        double E0 = 0.5 * dot(s.omega, body.inertia * s.omega);
        State e = run(s, body, none, 10.0, 0.001);
        Vec3 L1 = e.att.rotate(body.inertia * e.omega);
        double E1 = 0.5 * dot(e.omega, body.inertia * e.omega);
        check((L1 - L0).norm() < 1e-6, "torque-free tumble: angular momentum conserved");
        check(near(E1, E0, 1e-6), "torque-free tumble: rotational energy conserved");
        check(near(e.att.norm(), 1.0, 1e-12), "quaternion stays unit length");
    }

    // 4. RK4 is 4th order: halving dt should cut the error by about 16x.
    {
        State s;
        s.pos = {1, 0, 0};
        BodyProps body;
        ForceModel spring = [](double, const State& st, const BodyProps&, Vec3& F, Vec3& T) {
            F = Vec3{-st.pos.x, 0, 0};  // k = m = 1, so x(t) = cos(t)
            T = Vec3{};
        };
        double e1 = std::fabs(run(s, body, spring, 2.0, 0.1).pos.x - std::cos(2.0));
        double e2 = std::fabs(run(s, body, spring, 2.0, 0.05).pos.x - std::cos(2.0));
        double ratio = e1 / e2;
        std::printf("       convergence ratio = %.2f (expect about 16)\n", ratio);
        check(ratio > 12.0 && ratio < 20.0, "RK4 convergence is 4th order");
    }

    std::printf("%s\n", failures == 0 ? "All tests passed." : "Some tests FAILED.");
    return failures == 0 ? 0 : 1;
}
