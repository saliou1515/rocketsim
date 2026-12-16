#pragma once
#include "vec3.hpp"
#include "mat3.hpp"
#include <cmath>

// Unit quaternion representing attitude. Convention: (w, x, y, z), and
// rotate(v) takes a vector from the BODY frame to the WORLD frame.
struct Quat {
    double w{1}, x{0}, y{0}, z{0};

    Quat() = default;
    Quat(double w_, double x_, double y_, double z_) : w(w_), x(x_), y(y_), z(z_) {}

    // Rotation of `angle` radians about `axis`.
    static Quat fromAxisAngle(const Vec3& axis, double angle) {
        Vec3 a = axis.normalized();
        double s = std::sin(angle / 2.0);
        return {std::cos(angle / 2.0), a.x * s, a.y * s, a.z * s};
    }

    Quat operator*(const Quat& q) const {  // Hamilton product
        return {w * q.w - x * q.x - y * q.y - z * q.z,
                w * q.x + x * q.w + y * q.z - z * q.y,
                w * q.y - x * q.z + y * q.w + z * q.x,
                w * q.z + x * q.y - y * q.x + z * q.w};
    }

    Quat operator*(double s) const { return {w * s, x * s, y * s, z * s}; }
    Quat operator+(const Quat& q) const { return {w + q.w, x + q.x, y + q.y, z + q.z}; }

    Quat conjugate() const { return {w, -x, -y, -z}; }
    double norm() const { return std::sqrt(w * w + x * x + y * y + z * z); }

    Quat normalized() const {
        double n = norm();
        return n > 0.0 ? *this * (1.0 / n) : Quat{};
    }

    // Body -> world rotation: v' = q * v * q^-1
    Vec3 rotate(const Vec3& v) const {
        Vec3 u{x, y, z};
        Vec3 t = 2.0 * cross(u, v);
        return v + w * t + cross(u, t);
    }

    // World -> body rotation.
    Vec3 inverseRotate(const Vec3& v) const { return conjugate().rotate(v); }

    Mat3 toMatrix() const {
        Mat3 r;
        r.m[0][0] = 1 - 2 * (y * y + z * z);
        r.m[0][1] = 2 * (x * y - w * z);
        r.m[0][2] = 2 * (x * z + w * y);
        r.m[1][0] = 2 * (x * y + w * z);
        r.m[1][1] = 1 - 2 * (x * x + z * z);
        r.m[1][2] = 2 * (y * z - w * x);
        r.m[2][0] = 2 * (x * z - w * y);
        r.m[2][1] = 2 * (y * z + w * x);
        r.m[2][2] = 1 - 2 * (x * x + y * y);
        return r;
    }
};
