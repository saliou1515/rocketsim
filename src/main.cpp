// Part 3: simulate a full powered ascent and write flight.csv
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
    return 0;
}
