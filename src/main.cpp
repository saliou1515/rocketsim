// Part 4: simulate a flight, run simulated sensors through a Kalman filter,
// and write flight.csv and estimate.csv
#include "estimation.hpp"
#include "flight_sim.hpp"
#include <cstdio>

int main() {
    RocketConfig rocket;
    Motor motor = sampleMotor();
    FlightConfig fc;

    FlightResult r = simulateFlight(rocket, motor, fc);

    std::printf("static margin:    %.2f calibers\n", rocket.staticMarginCal());
    std::printf("total impulse:    %.0f N*s\n", motor.totalImpulse());
    std::printf("rail exit speed:  %.1f m/s\n", r.railExitSpeed);
    std::printf("burnout:          t=%.2f s, alt=%.0f m, speed=%.0f m/s\n",
                r.burnoutTime, r.burnoutAltitude, r.burnoutSpeed);
    std::printf("max speed:        %.0f m/s (Mach %.2f)\n", r.maxSpeed, r.maxMach);
    std::printf("apogee:           %.0f m at t=%.1f s\n", r.apogee, r.apogeeTime);

    std::FILE* f = std::fopen("flight.csv", "w");
    if (!f) { std::perror("flight.csv"); return 1; }
    std::fprintf(f, "t,x,y,z,vx,vy,vz,mass,thrust,mach,alpha_deg\n");
    for (const Sample& s : r.log)
        std::fprintf(f, "%.3f,%.3f,%.3f,%.3f,%.3f,%.3f,%.3f,%.4f,%.2f,%.4f,%.3f\n",
                     s.t, s.pos.x, s.pos.y, s.pos.z, s.vel.x, s.vel.y, s.vel.z,
                     s.mass, s.thrust, s.mach, s.alphaDeg);
    std::fclose(f);
    std::printf("wrote flight.csv (%zu rows)\n", r.log.size());

    // Sensors + navigation filter
    SensorConfig sensors;
    FilterConfig filter;
    EstimationOptions opt;
    EstimationResult kf = runEstimation(r, sensors, filter, opt);
    opt.useAiding = false;
    EstimationResult dr = runEstimation(r, sensors, filter, opt);

    std::printf("\nnavigation (rms error vs truth):\n");
    std::printf("  IMU only (dead reckoning): %.2f m position\n", dr.rmsPosErr);
    std::printf("  Kalman filter:             %.2f m position, %.2f m/s velocity\n",
                kf.rmsPosErr, kf.rmsVelErr);
    std::printf("  apogee: true %.1f m, estimated %.1f m\n", kf.trueApogee, kf.estApogee);

    std::FILE* g = std::fopen("estimate.csv", "w");
    if (!g) { std::perror("estimate.csv"); return 1; }
    std::fprintf(g, "t,true_x,true_y,true_z,est_x,est_y,est_z,true_vz,est_vz,sigma_z,bias_x,bias_y,bias_z\n");
    for (const EstimateSample& e : kf.log)
        std::fprintf(g, "%.3f,%.3f,%.3f,%.3f,%.3f,%.3f,%.3f,%.3f,%.3f,%.3f,%.4f,%.4f,%.4f\n",
                     e.t, e.truePos.x, e.truePos.y, e.truePos.z, e.estPos.x, e.estPos.y, e.estPos.z,
                     e.trueVel.z, e.estVel.z, e.posSigma.z, e.estBias.x, e.estBias.y, e.estBias.z);
    std::fclose(g);
    std::printf("wrote estimate.csv (%zu rows)\n", kf.log.size());
    return 0;
}
