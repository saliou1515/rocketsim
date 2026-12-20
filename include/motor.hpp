#pragma once
#include <stdexcept>
#include <utility>
#include <vector>

// Solid rocket motor described by a piecewise-linear thrust curve.
// Propellant is assumed to burn in proportion to the impulse delivered,
// i.e. a constant effective exhaust velocity.
class Motor {
public:
    // curve: (time s, thrust N) points, sorted by time, starting at t = 0.
    Motor(std::vector<std::pair<double, double>> curve, double propellantMass)
        : curve_(std::move(curve)), propellantMass_(propellantMass) {
        if (curve_.size() < 2) throw std::invalid_argument("thrust curve needs 2+ points");
        total_ = impulseUpTo(curve_.back().first);
    }

    double burnTime() const { return curve_.back().first; }
    double totalImpulse() const { return total_; }
    double propellantMass() const { return propellantMass_; }
    double exhaustVelocity() const { return total_ / propellantMass_; }

    // Same burn shape with thrust (and propellant) scaled by `factor`: a motor with
    // a different total impulse but the same exhaust velocity.
    Motor scaled(double factor) const {
        std::vector<std::pair<double, double>> c = curve_;
        for (auto& point : c) point.second *= factor;
        return Motor(c, propellantMass_ * factor);
    }

    double thrust(double t) const {
        if (t < 0.0 || t >= burnTime()) return 0.0;
        for (size_t i = 1; i < curve_.size(); ++i) {
            if (t <= curve_[i].first) {
                double t0 = curve_[i - 1].first, f0 = curve_[i - 1].second;
                double t1 = curve_[i].first, f1 = curve_[i].second;
                return f0 + (f1 - f0) * (t - t0) / (t1 - t0);
            }
        }
        return 0.0;
    }

    // Integral of thrust from 0 to t (N*s), exact for a piecewise-linear curve.
    double impulseUpTo(double t) const {
        double sum = 0.0;
        for (size_t i = 1; i < curve_.size(); ++i) {
            double t0 = curve_[i - 1].first, f0 = curve_[i - 1].second;
            double t1 = curve_[i].first, f1 = curve_[i].second;
            if (t >= t1) {
                sum += 0.5 * (f0 + f1) * (t1 - t0);
            } else if (t > t0) {
                double ft = f0 + (f1 - f0) * (t - t0) / (t1 - t0);
                sum += 0.5 * (f0 + ft) * (t - t0);
                break;
            } else {
                break;
            }
        }
        return sum;
    }

    double propellantRemaining(double t) const {
        return propellantMass_ * (1.0 - impulseUpTo(t) / total_);
    }

private:
    std::vector<std::pair<double, double>> curve_;
    double propellantMass_;
    double total_{0.0};
};

// Illustrative motor (NOT real data). Swap in a real curve from a .eng file,
// e.g. downloaded from thrustcurve.org.
inline Motor sampleMotor() {
    return Motor({{0.00, 0.0},
                  {0.05, 320.0},
                  {0.30, 300.0},
                  {1.80, 260.0},
                  {2.30, 120.0},
                  {2.50, 0.0}},
                 0.31);
}
