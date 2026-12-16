#pragma once
#include "vec3.hpp"
#include <cmath>

// Minimal 3x3 matrix, row-major. Needed for the inertia tensor and
// rotation matrices.
struct Mat3 {
    double m[3][3] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}};

    static Mat3 identity() {
        Mat3 r;
        r.m[0][0] = r.m[1][1] = r.m[2][2] = 1.0;
        return r;
    }

    static Mat3 diag(double a, double b, double c) {
        Mat3 r;
        r.m[0][0] = a; r.m[1][1] = b; r.m[2][2] = c;
        return r;
    }

    Vec3 operator*(const Vec3& v) const {
        return {m[0][0] * v.x + m[0][1] * v.y + m[0][2] * v.z,
                m[1][0] * v.x + m[1][1] * v.y + m[1][2] * v.z,
                m[2][0] * v.x + m[2][1] * v.y + m[2][2] * v.z};
    }

    Mat3 operator*(const Mat3& o) const {
        Mat3 r;
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
                for (int k = 0; k < 3; ++k)
                    r.m[i][j] += m[i][k] * o.m[k][j];
        return r;
    }

    Mat3 transpose() const {
        Mat3 r;
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
                r.m[i][j] = m[j][i];
        return r;
    }

    double det() const {
        return m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
             - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
             + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);
    }

    // Inverse via the adjugate. Caller should make sure det() != 0.
    Mat3 inverse() const {
        double d = det();
        Mat3 r;
        r.m[0][0] =  (m[1][1] * m[2][2] - m[1][2] * m[2][1]) / d;
        r.m[0][1] = -(m[0][1] * m[2][2] - m[0][2] * m[2][1]) / d;
        r.m[0][2] =  (m[0][1] * m[1][2] - m[0][2] * m[1][1]) / d;
        r.m[1][0] = -(m[1][0] * m[2][2] - m[1][2] * m[2][0]) / d;
        r.m[1][1] =  (m[0][0] * m[2][2] - m[0][2] * m[2][0]) / d;
        r.m[1][2] = -(m[0][0] * m[1][2] - m[0][2] * m[1][0]) / d;
        r.m[2][0] =  (m[1][0] * m[2][1] - m[1][1] * m[2][0]) / d;
        r.m[2][1] = -(m[0][0] * m[2][1] - m[0][1] * m[2][0]) / d;
        r.m[2][2] =  (m[0][0] * m[1][1] - m[0][1] * m[1][0]) / d;
        return r;
    }
};
