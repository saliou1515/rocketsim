// Minimal test harness: no external dependencies.
#include "vec3.hpp"
#include "mat3.hpp"
#include "quat.hpp"
#include <cmath>
#include <cstdio>

static int failures = 0;

static void check(bool ok, const char* name) {
    std::printf("[%s] %s\n", ok ? "PASS" : "FAIL", name);
    if (!ok) ++failures;
}

static bool near(double a, double b, double tol = 1e-9) { return std::fabs(a - b) < tol; }
static bool near(const Vec3& a, const Vec3& b, double tol = 1e-9) {
    return near(a.x, b.x, tol) && near(a.y, b.y, tol) && near(a.z, b.z, tol);
}

int main() {
    const double pi = std::acos(-1.0);

    // Vec3
    Vec3 a{1, 0, 0}, b{0, 1, 0};
    check(near(cross(a, b), Vec3{0, 0, 1}), "cross: x cross y = z");
    check(near(dot(a, b), 0.0), "dot: x . y = 0");
    check(near(Vec3{3, 4, 0}.norm(), 5.0), "norm: 3-4-5");

    // Quat: 90 deg about z sends x-axis to y-axis
    Quat qz = Quat::fromAxisAngle({0, 0, 1}, pi / 2);
    check(near(qz.rotate({1, 0, 0}), Vec3{0, 1, 0}), "quat: 90 deg about z maps x to y");
    check(near(qz.inverseRotate(qz.rotate({1, 2, 3})), Vec3{1, 2, 3}), "quat: inverse undoes rotate");

    // Quat vs matrix should agree
    Quat q = Quat::fromAxisAngle({1, 2, 3}, 0.7);
    Vec3 v{0.3, -1.2, 2.0};
    check(near(q.rotate(v), q.toMatrix() * v), "quat: rotate matches toMatrix");

    // Mat3
    Mat3 inertia = Mat3::diag(2.0, 3.0, 4.0);
    Mat3 prod = inertia * inertia.inverse();
    bool ident = true;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            ident = ident && near(prod.m[i][j], i == j ? 1.0 : 0.0);
    check(ident, "mat3: A * A^-1 = I");

    std::printf("%s\n", failures == 0 ? "All tests passed." : "Some tests FAILED.");
    return failures == 0 ? 0 : 1;
}
