#pragma once
#include <cmath>

// Small fixed-size matrix, just enough for a Kalman filter.
template <int R, int C>
struct Matrix {
    double a[R][C] = {};

    double& operator()(int i, int j) { return a[i][j]; }
    double operator()(int i, int j) const { return a[i][j]; }

    static Matrix identity() {
        static_assert(R == C, "identity needs a square matrix");
        Matrix m;
        for (int i = 0; i < R; ++i) m.a[i][i] = 1.0;
        return m;
    }

    Matrix operator+(const Matrix& o) const {
        Matrix m;
        for (int i = 0; i < R; ++i)
            for (int j = 0; j < C; ++j) m.a[i][j] = a[i][j] + o.a[i][j];
        return m;
    }
    Matrix operator-(const Matrix& o) const {
        Matrix m;
        for (int i = 0; i < R; ++i)
            for (int j = 0; j < C; ++j) m.a[i][j] = a[i][j] - o.a[i][j];
        return m;
    }
    Matrix operator*(double s) const {
        Matrix m;
        for (int i = 0; i < R; ++i)
            for (int j = 0; j < C; ++j) m.a[i][j] = a[i][j] * s;
        return m;
    }
    Matrix<C, R> transpose() const {
        Matrix<C, R> m;
        for (int i = 0; i < R; ++i)
            for (int j = 0; j < C; ++j) m.a[j][i] = a[i][j];
        return m;
    }
};

template <int R, int K, int C>
Matrix<R, C> operator*(const Matrix<R, K>& x, const Matrix<K, C>& y) {
    Matrix<R, C> m;
    for (int i = 0; i < R; ++i)
        for (int j = 0; j < C; ++j) {
            double sum = 0.0;
            for (int k = 0; k < K; ++k) sum += x.a[i][k] * y.a[k][j];
            m.a[i][j] = sum;
        }
    return m;
}

