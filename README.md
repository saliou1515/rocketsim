# rocketsim

A 6-degree-of-freedom rocket flight simulator in C++17 with simulated avionics sensors,
a Kalman-filter navigation estimator, and a Monte Carlo dispersion analysis. No external
dependencies for the C++ code.

![Flight](docs/flight.png)

## What it does

- **Rigid-body dynamics:** position, velocity, quaternion attitude, and body rates,
  integrated with a 4th-order Runge-Kutta stepper (Newton's laws plus Euler's rotation equation).
- **Vehicle model:** ISA atmosphere (0-20 km), thrust-curve motor with propellant mass loss,
  axial drag, normal force and pitch damping at the center of pressure, launch rail.
- **Sensors:** simulated IMU (accelerometer + gyro with noise and bias), barometer, and GPS.
- **Navigation:** a 9-state Kalman filter (position, velocity, accelerometer bias) with
  gyro-integrated attitude, fusing IMU, barometer, and GPS.
- **Monte Carlo:** flies hundreds of randomized flights (thrust, mass, drag, CP, rail angle, wind).

## Results

Nominal flight (illustrative motor, 3.3 kg liftoff mass, 85 degree rail):

| Quantity | Value |
|---|---|
| Rail exit speed | 22.4 m/s |
| Burnout | 2.5 s, 230 m, 156 m/s |
| Max speed | 157 m/s (Mach 0.46) |
| Apogee | 1035 m at 14.5 s |

Monte Carlo (200 flights, 1-sigma inputs: thrust 3%, dry mass 0.05 kg, drag 8%,
CP 1 cm, rail angle 1 degree, wind 2 m/s per horizontal axis):

| Quantity | Mean | Std dev | 5%-95% range |
|---|---|---|---|
| Apogee | 1024 m | 54 m | 935 - 1116 m |
| Distance from pad at apogee | 195 m | 71 m | 91 - 316 m |
| Rail exit speed | 22.4 m/s | 0.4 m/s | 21.7 - 23.1 m/s |

No flight left the rail below 15 m/s or had a static margin below 1 caliber.
Apogee is most sensitive to motor thrust (correlation +0.8), and a stable rocket
weathercocks into the wind, so the apogee point shifts upwind.

Navigation (Kalman filter vs truth, per flight): about 0.5 m RMS position error
(worst of 200 flights: 0.95 m) and an apogee estimate within about 0.4 m. Integrating the
same IMU with no aiding drifts by roughly 7-13 m.

![Navigation](docs/navigation.png)
![Monte Carlo](docs/monte_carlo.png)

## Build and run

Requires a C++17 compiler and CMake (Ubuntu: `sudo apt install build-essential cmake`).

```bash
mkdir build && cd build
cmake .. && make
ctest                 # run all tests
./rocketsim           # one flight + navigation; writes flight.csv and estimate.csv
./montecarlo 200      # 200 randomized flights; writes monte_carlo.csv
cd .. && python3 scripts/plot_results.py   # needs numpy and matplotlib
```

## Project layout

```
include/   header-only library
  vec3, mat3, quat      math
  rigid_body            state, equations of motion, RK4
  atmosphere, motor     environment and propulsion
  rocket                mass properties, aerodynamics, force model
  flight_sim            launch rail and flight loop
  sensors, kalman,      sensor models, Kalman filter, replay of a flight through them
  estimation
  monte_carlo           randomized flights and statistics
src/       rocketsim (main demo), montecarlo
tests/     unit and integration tests (55 checks across 5 programs)
scripts/   plotting
```

## Testing

Tests compare against known answers: closed-form free fall, the rocket equation
(burnout velocity with drag off), conservation of angular momentum and energy for a
torque-free tumble, RK4's 4th-order convergence, ISA table values, the textbook
Kalman update, and filter consistency over multiple random seeds.

## Limitations

- Flat, non-rotating Earth; constant gravity; constant wind per flight; atmosphere to 20 km.
- Constant drag coefficient (no Mach dependence); no recovery system, so flights end at apogee.
- Center of gravity is held fixed as propellant burns.
- The motor curve is illustrative, not data from a real motor.
- Navigation attitude comes from gyro integration only. Attitude error is the largest error
  source, and the next step would be an error-state EKF that estimates attitude and gyro bias.
- GPS is modeled without dropouts. Nothing here is flight software.
