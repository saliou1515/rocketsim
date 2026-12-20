#include "monte_carlo.hpp"
#include <cmath>
#include <cstdio>

static int failures = 0;
static void check(bool ok, const char* name) {
    std::printf("[%s] %s\n", ok ? "PASS" : "FAIL", name);
    if (!ok) ++failures;
}
static bool near(double a, double b, double tol) { return std::fabs(a - b) < tol; }

static double correlation(const std::vector<double>& x, const std::vector<double>& y) {
    const double n = static_cast<double>(x.size());
    double mx = 0, my = 0;
    for (size_t i = 0; i < x.size(); ++i) { mx += x[i]; my += y[i]; }
    mx /= n; my /= n;
    double sxy = 0, sxx = 0, syy = 0;
    for (size_t i = 0; i < x.size(); ++i) {
        sxy += (x[i] - mx) * (y[i] - my);
        sxx += (x[i] - mx) * (x[i] - mx);
        syy += (y[i] - my) * (y[i] - my);
    }
    return sxy / std::sqrt(sxx * syy);
}

int main() {
    // ---- Statistics helpers ----
    {
        Stats s = computeStats({1, 2, 3, 4, 5});
        check(near(s.mean, 3.0, 1e-12) && near(s.p50, 3.0, 1e-12), "stats: mean and median");
        check(near(s.stddev, std::sqrt(2.5), 1e-12), "stats: sample standard deviation");
        check(near(s.p05, 1.2, 1e-12) && near(s.p95, 4.8, 1e-12), "stats: percentiles interpolate");
        check(near(s.min, 1.0, 1e-12) && near(s.max, 5.0, 1e-12), "stats: min and max");
    }

    RocketConfig rocket;
    Motor motor = sampleMotor();
    FlightConfig fc;

    // ---- Motor scaling ----
    {
        Motor m2 = motor.scaled(1.1);
        check(near(m2.totalImpulse(), 1.1 * motor.totalImpulse(), 1e-9) &&
              near(m2.exhaustVelocity(), motor.exhaustVelocity(), 1e-9),
              "motor: scaling changes impulse but not exhaust velocity");
    }

    // ---- No uncertainty: every run must equal the nominal flight ----
    {
        MonteCarloConfig mc;
        mc.runs = 3;
        mc.thrustSigma = mc.dryMassSigma = mc.cdSigma = mc.cpSigma = 0.0;
        mc.elevationSigmaDeg = mc.windSigma = 0.0;
        mc.runNavigation = false;
        auto runs = runMonteCarlo(rocket, motor, fc, mc);
        FlightResult nominal = simulateFlight(rocket, motor, fc);
        check(near(runs[0].apogee, nominal.apogee, 1e-9) && near(runs[2].apogee, nominal.apogee, 1e-9),
              "monte carlo: zero uncertainty reproduces the nominal flight");
    }

    // ---- Reproducibility: same seed, same answers ----
    {
        MonteCarloConfig mc;
        mc.runs = 5;
        mc.runNavigation = false;
        auto a = runMonteCarlo(rocket, motor, fc, mc);
        auto b = runMonteCarlo(rocket, motor, fc, mc);
        bool same = true;
        for (size_t i = 0; i < a.size(); ++i) same = same && a[i].apogee == b[i].apogee;
        check(same, "monte carlo: same seed gives identical results");
    }

    // ---- Physics sanity: the right inputs drive the right outputs ----
    {
        MonteCarloConfig mc;
        mc.runs = 40;
        mc.runNavigation = false;
        auto runs = runMonteCarlo(rocket, motor, fc, mc);

        auto apogee = column(runs, [](const RunResult& r) { return r.apogee; });
        auto thrust = column(runs, [](const RunResult& r) { return r.thrustScale; });
        auto cd = column(runs, [](const RunResult& r) { return r.cd; });
        auto windX = column(runs, [](const RunResult& r) { return r.wind.x; });
        auto driftX = column(runs, [](const RunResult& r) { return r.apogeeX; });
        double cThrust = correlation(thrust, apogee), cCd = correlation(cd, apogee);
        double cWind = correlation(windX, driftX);
        std::printf("       correlation with apogee: thrust %+.2f, drag %+.2f; wind vs drift %+.2f\n",
                    cThrust, cCd, cWind);
        check(cThrust > 0.5, "monte carlo: more thrust means higher apogee");
        check(cCd < -0.3, "monte carlo: more drag means lower apogee");
        // A stable rocket weathercocks: it turns into the relative wind and arcs UPWIND.
        check(cWind < -0.3, "monte carlo: rocket weathercocks into the wind (apogee drifts upwind)");
        for (const RunResult& r : runs)
            if (!(r.apogee > 300.0 && r.apogee < 5000.0)) { failures++; std::printf("[FAIL] implausible apogee %.1f\n", r.apogee); break; }
    }

    std::printf("%s\n", failures == 0 ? "All tests passed." : "Some tests FAILED.");
    return failures == 0 ? 0 : 1;
}
