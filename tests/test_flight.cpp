#include "flight_sim.hpp"
#include <cmath>
#include <cstdio>

static int failures = 0;
static void check(bool ok, const char* name) {
    std::printf("[%s] %s\n", ok ? "PASS" : "FAIL", name);
    if (!ok) ++failures;
}
static bool near(double a, double b, double tol) { return std::fabs(a - b) < tol; }
static bool relNear(double a, double b, double rel) { return std::fabs(a - b) <= rel * std::fabs(b); }

int main() {
    // ---- Atmosphere (values from the standard ISA table) ----
    {
        Atmosphere a0 = isa(0.0);
        check(near(a0.temperature, 288.15, 1e-9) && relNear(a0.pressure, 101325.0, 1e-9) &&
              relNear(a0.density, 1.225, 1e-3), "ISA sea level: 288.15 K, 101325 Pa, 1.225 kg/m^3");
        Atmosphere a5 = isa(5000.0);
        check(relNear(a5.pressure, 54019.0, 2e-3) && relNear(a5.density, 0.7364, 2e-3),
              "ISA 5 km: about 54019 Pa, 0.7364 kg/m^3");
        Atmosphere a11 = isa(11000.0);
        check(near(a11.temperature, 216.65, 1e-6) && relNear(a11.pressure, 22632.0, 2e-3),
              "ISA 11 km: 216.65 K, about 22632 Pa");
        check(isa(15000.0).density < isa(11000.0).density, "density decreases with altitude");
    }

    // ---- Motor ----
    {
        Motor m({{0.0, 0.0}, {1.0, 100.0}, {3.0, 100.0}, {4.0, 0.0}}, 0.5);
        // Trapezoids: 50 + 200 + 50 = 300 N*s
        check(near(m.totalImpulse(), 300.0, 1e-9), "motor: total impulse matches hand calculation");
        check(near(m.thrust(0.5), 50.0, 1e-9) && near(m.thrust(2.0), 100.0, 1e-9),
              "motor: thrust interpolates linearly");
        check(m.thrust(5.0) == 0.0, "motor: no thrust after burnout");
        check(near(m.propellantRemaining(0.0), 0.5, 1e-12) && near(m.propellantRemaining(4.0), 0.0, 1e-12),
              "motor: propellant goes from full to empty");
        check(near(m.propellantRemaining(1.0), 0.5 * (1.0 - 50.0 / 300.0), 1e-12),
              "motor: propellant tracks delivered impulse");
    }

    // ---- Aerodynamics ----
    {
        RocketConfig cfg;
        const double alpha = 5.0 * std::acos(-1.0) / 180.0;
        const double V = 100.0;
        Atmosphere atm = isa(0.0);
        const double q = 0.5 * atm.density * V * V;
        const double A = cfg.refArea();
        const double d = cfg.cpFromNose - cfg.cgFromNose;

        // Airflow along world +x, nose pitched up by alpha.
        State s;
        s.vel = {V, 0, 0};
        s.att = Quat::fromAxisAngle({0, 1, 0}, -alpha);
        Vec3 F, T;
        aeroForces(cfg, atm, s, Vec3{}, F, T);
        double expected = d * q * A * cfg.cnAlpha * std::sin(alpha);
        check(relNear(T.y, expected, 1e-9), "aero: pitching torque equals q*A*Cna*d*sin(alpha)");
        check(T.y > 0.0, "aero: stable rocket gets a nose-down (restoring) torque when nose is up");

        RocketConfig unstable = cfg;
        unstable.cpFromNose = 0.9;  // CP ahead of CG
        aeroForces(unstable, atm, s, Vec3{}, F, T);
        check(T.y < 0.0, "aero: unstable rocket (CP ahead of CG) gets a diverging torque");

        // Pitch damping: spinning about y with zero angle of attack must be opposed.
        State sp;
        sp.vel = {V, 0, 0};
        sp.omega = {0, 5.0, 0};
        aeroForces(cfg, atm, sp, Vec3{}, F, T);
        check(relNear(T.y, -q * A * cfg.cnAlpha * d * d * 5.0 / V, 1e-9),
              "aero: pitch damping torque opposes rotation");

        // Drag opposes motion.
        State sd;
        sd.vel = {V, 0, 0};
        aeroForces(cfg, atm, sd, Vec3{}, F, T);
        check(relNear(F.x, -q * A * cfg.cd, 1e-9) && near(T.norm(), 0.0, 1e-12),
              "aero: pure drag when aligned with the flow");
    }

    // ---- Full flight vs the rocket equation ----
    {
        // Vertical, no aerodynamics. Then the burnout velocity must be
        //   v = ve * ln(m0/mf) - g*t
        RocketConfig cfg;
        cfg.cd = 0.0;
        cfg.cnAlpha = 0.0;
        Motor motor = sampleMotor();
        FlightConfig fc;
        fc.elevationDeg = 90.0;
        FlightResult r = simulateFlight(cfg, motor, fc);

        double m0 = cfg.dryMass + motor.propellantMass();
        double mf = cfg.dryMass;
        double expected = motor.exhaustVelocity() * std::log(m0 / mf) - kGravity * r.burnoutTime;
        std::printf("       burnout vz: sim %.3f m/s, rocket equation %.3f m/s\n", r.burnoutVz, expected);
        check(near(r.burnoutVz, expected, 0.5), "flight: burnout velocity matches the rocket equation");
    }

    // ---- Full flight with drag: sanity checks ----
    {
        RocketConfig cfg;
        Motor motor = sampleMotor();
        FlightConfig fc;
        FlightResult r = simulateFlight(cfg, motor, fc);
        check(r.apogee > 300.0 && r.apogee < 5000.0, "flight: apogee is plausible");
        check(r.railExitSpeed > 15.0, "flight: rail exit speed is safe (> 15 m/s)");

        // Only judge angle of attack while the rocket is flying fast. Near apogee the
        // airspeed is tiny and the nose naturally lags the changing flight path.
        double maxAlpha = 0.0;
        for (const Sample& smp : r.log)
            if (smp.vel.norm() > 30.0) maxAlpha = std::max(maxAlpha, smp.alphaDeg);
        std::printf("       max alpha above 30 m/s = %.2f deg\n", maxAlpha);
        check(maxAlpha < 5.0, "flight: stable rocket stays near zero angle of attack at speed");

        RocketConfig noDrag = cfg;
        noDrag.cd = 0.0;
        check(simulateFlight(noDrag, motor, fc).apogee > r.apogee, "flight: drag lowers apogee");
    }

    std::printf("%s\n", failures == 0 ? "All tests passed." : "Some tests FAILED.");
    return failures == 0 ? 0 : 1;
}
