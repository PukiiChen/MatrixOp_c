#include "matrixOp.h"
#include <math.h>
#include <stdlib.h>

#define EPSILON 1e-6f

/* Determinant of a 2x2 row-major matrix. */
float det2x2(float* matrix)
{
    if (matrix == NULL) {
        return 0.0f;
    }
    return matrix[0] * matrix[3] - matrix[1] * matrix[2];
}

/* Determinant of a 3x3 row-major matrix via first-row cofactor expansion. */
float det3x3(float* matrix)
{
    if (matrix == NULL) {
        return 0.0f;
    }

    float sum = 0.0f;
    for (int col = 0; col < 3; ++col) {
        float minor[4];
        int m = 0;
        for (int row = 1; row < 3; ++row) {
            for (int c = 0; c < 3; ++c) {
                if (c != col) {
                    minor[m++] = matrix[row * 3 + c];
                }
            }
        }

        float sign = (col % 2 == 0) ? 1.0f : -1.0f;
        sum += sign * matrix[col] * det2x2(minor);
    }
    return sum;
}

/* Adjugate (transposed cofactor matrix) of a 3x3 row-major matrix. */
float* Adjoint(float* matrix, int size)
{
    if (matrix == NULL || size != 3) {
        return NULL;
    }

    float* adj = (float*)malloc((size_t)size * (size_t)size * sizeof(float));
    if (adj == NULL) {
        return NULL;
    }

    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            float minor[4];
            int m = 0;
            for (int row = 0; row < 3; ++row) {
                if (row == i) {
                    continue;
                }
                for (int col = 0; col < 3; ++col) {
                    if (col != j) {
                        minor[m++] = matrix[row * 3 + col];
                    }
                }
            }

            float sign = ((i + j) % 2 == 0) ? 1.0f : -1.0f;
            adj[j * 3 + i] = sign * det2x2(minor);
        }
    }

    return adj;
}

/* Inverse of a 3x3 matrix using det3x3 and Adjoint; NULL if singular. */
float* Inverse(float* matrix, int size)
{
    if (matrix == NULL || size != 3) {
        return NULL;
    }

    float det = det3x3(matrix);
    if (fabsf(det) < EPSILON) {
        return NULL;
    }

    float* adj = Adjoint(matrix, size);
    if (adj == NULL) {
        return NULL;
    }

    float invDet = 1.0f / det;
    for (int i = 0; i < 9; ++i) {
        adj[i] *= invDet;
    }

    return adj;
}

/* Moore-Penrose pseudo-inverse (rows x cols -> cols x rows) via one-sided Jacobi SVD.
 * Works for any shape and rank, including singular 3x3 matrices.
 */
float* pseudoInverse(float* matrix, int rows, int cols)
{
    if (matrix == NULL || rows <= 0 || cols <= 0) {
        return NULL;
    }

    int n = cols;
    double* B = (double*)calloc((size_t)rows * (size_t)n, sizeof(double));
    double* V = (double*)calloc((size_t)n * (size_t)n, sizeof(double));
    double* sigma2 = (double*)calloc((size_t)n, sizeof(double));
    float* pinv = (float*)malloc((size_t)cols * (size_t)rows * sizeof(float));
    if (B == NULL || V == NULL || sigma2 == NULL || pinv == NULL) {
        free(B);
        free(V);
        free(sigma2);
        free(pinv);
        return NULL;
    }

    for (int i = 0; i < rows; ++i) {
        for (int j = 0; j < n; ++j) {
            B[i * n + j] = matrix[i * cols + j];
        }
    }
    for (int k = 0; k < n; ++k) {
        V[k * n + k] = 1.0;
    }

    /* Jacobi rotations diagonalize B^T B, accumulating V so that B = A * V. */
    for (int sweep = 0; sweep < 100; ++sweep) {
        int rotated = 0;
        for (int p = 0; p < n; ++p) {
            for (int q = p + 1; q < n; ++q) {
                double alpha = 0.0, beta = 0.0, gamma = 0.0;
                for (int i = 0; i < rows; ++i) {
                    double bp = B[i * n + p];
                    double bq = B[i * n + q];
                    alpha += bp * bp;
                    beta += bq * bq;
                    gamma += bp * bq;
                }
                if (alpha == 0.0 || beta == 0.0 ||
                    fabs(gamma) <= 1e-12 * sqrt(alpha * beta)) {
                    continue;
                }

                rotated = 1;
                double zeta = (beta - alpha) / (2.0 * gamma);
                double t = (zeta >= 0.0)
                    ? 1.0 / (zeta + sqrt(1.0 + zeta * zeta))
                    : -1.0 / (-zeta + sqrt(1.0 + zeta * zeta));
                double c = 1.0 / sqrt(1.0 + t * t);
                double s = c * t;

                for (int i = 0; i < rows; ++i) {
                    double bp = B[i * n + p];
                    double bq = B[i * n + q];
                    B[i * n + p] = c * bp - s * bq;
                    B[i * n + q] = s * bp + c * bq;
                }
                for (int k = 0; k < n; ++k) {
                    double vp = V[k * n + p];
                    double vq = V[k * n + q];
                    V[k * n + p] = c * vp - s * vq;
                    V[k * n + q] = s * vp + c * vq;
                }
            }
        }
        if (!rotated) {
            break;
        }
    }

    double maxSigma2 = 0.0;
    for (int k = 0; k < n; ++k) {
        double sum = 0.0;
        for (int i = 0; i < rows; ++i) {
            double b = B[i * n + k];
            sum += b * b;
        }
        sigma2[k] = sum;
        if (sum > maxSigma2) {
            maxSigma2 = sum;
        }
    }
    double threshold = 1e-12 * maxSigma2;

    /* A^+ = V * Sigma^-2 * B^T */
    for (int j = 0; j < cols; ++j) {
        for (int i = 0; i < rows; ++i) {
            double sum = 0.0;
            for (int k = 0; k < n; ++k) {
                if (sigma2[k] > threshold) {
                    sum += V[j * n + k] * B[i * n + k] / sigma2[k];
                }
            }
            pinv[j * rows + i] = (float)sum;
        }
    }

    free(B);
    free(V);
    free(sigma2);
    return pinv;
}
