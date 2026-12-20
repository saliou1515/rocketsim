// Part 5: fly the rocket many times with randomized inputs and summarize the spread.
// Usage: ./montecarlo [runs]
#include "monte_carlo.hpp"
#include <cstdio>
#include <cstdlib>

static void printStats(const char* name, const Stats& s) {
    std::printf("  %-24s mean %8.2f   std %7.2f   5%%-95%% [%8.2f, %8.2f]   min %8.2f   max %8.2f\n",
                name, s.mean, s.stddev, s.p05, s.p95, s.min, s.max);
}

int main(int argc, char** argv) {
    MonteCarloConfig mc;
    if (argc > 1) mc.runs = std::max(1, std::atoi(argv[1]));

    RocketConfig rocket;
    Motor motor = sampleMotor();
    FlightConfig fc;

    std::vector<RunResult> runs = runMonteCarlo(rocket, motor, fc, mc);

    std::printf("Monte Carlo: %d flights, seed %llu\n\n", mc.runs,
                static_cast<unsigned long long>(mc.seed));
    printStats("apogee (m)", computeStats(column(runs, [](const RunResult& r) { return r.apogee; })));
    printStats("apogee time (s)", computeStats(column(runs, [](const RunResult& r) { return r.apogeeTime; })));
    printStats("downrange at apogee (m)", computeStats(column(runs, [](const RunResult& r) {
                   return std::sqrt(r.apogeeX * r.apogeeX + r.apogeeY * r.apogeeY); })));
    printStats("max speed (m/s)", computeStats(column(runs, [](const RunResult& r) { return r.maxSpeed; })));
    printStats("max Mach", computeStats(column(runs, [](const RunResult& r) { return r.maxMach; })));
    printStats("rail exit speed (m/s)", computeStats(column(runs, [](const RunResult& r) { return r.railExitSpeed; })));
    printStats("max AoA above 30 m/s", computeStats(column(runs, [](const RunResult& r) { return r.maxAlphaDeg; })));

    int slowRail = 0, lowMargin = 0;
    for (const RunResult& r : runs) {
        if (r.railExitSpeed < 15.0) ++slowRail;
        if (r.staticMarginCal < 1.0) ++lowMargin;
    }
    std::printf("\n  rail exit below 15 m/s:  %d of %d flights\n", slowRail, mc.runs);
    std::printf("  static margin below 1.0: %d of %d flights\n", lowMargin, mc.runs);

    if (mc.runNavigation) {
        std::printf("\nNavigation filter on every flight:\n");
        printStats("rms position error (m)", computeStats(column(runs, [](const RunResult& r) { return r.navRmsPos; })));
        printStats("apogee estimate err (m)", computeStats(column(runs, [](const RunResult& r) { return r.navApogeeErr; })));
    }

    std::FILE* f = std::fopen("monte_carlo.csv", "w");
    if (!f) { std::perror("monte_carlo.csv"); return 1; }
    std::fprintf(f, "thrust_scale,dry_mass,cd,cp_from_nose,elevation_deg,wind_x,wind_y,"
                    "apogee,apogee_time,apogee_x,apogee_y,max_speed,max_mach,rail_exit_speed,"
                    "max_alpha_deg,static_margin,nav_rms_pos,nav_apogee_err\n");
    for (const RunResult& r : runs)
        std::fprintf(f, "%.4f,%.4f,%.4f,%.4f,%.3f,%.3f,%.3f,%.2f,%.2f,%.2f,%.2f,%.2f,%.4f,%.2f,%.3f,%.3f,%.3f,%.3f\n",
                     r.thrustScale, r.dryMass, r.cd, r.cpFromNose, r.elevationDeg, r.wind.x, r.wind.y,
                     r.apogee, r.apogeeTime, r.apogeeX, r.apogeeY, r.maxSpeed, r.maxMach, r.railExitSpeed,
                     r.maxAlphaDeg, r.staticMarginCal, r.navRmsPos, r.navApogeeErr);
    std::fclose(f);
    std::printf("\nwrote monte_carlo.csv (%zu rows)\n", runs.size());
    return 0;
}

