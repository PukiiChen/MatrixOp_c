#include <math.h>
#include <stdlib.h>

/* Determinant of a 2x2 row-major matrix; caller owns the returned value. */
float* determinant2x2(float* A)
{
    if (A == NULL) {
        return NULL;
    }

    float* det = (float*)malloc(sizeof(float));
    if (det == NULL) {
        return NULL;
    }

    *det = A[0] * A[3] - A[1] * A[2];
    return det;
}

/* Determinant of a 3x3 row-major matrix via first-row cofactor expansion. */
float* determinant3x3(float* A)
{
    if (A == NULL) {
        return NULL;
    }

    float* det = (float*)malloc(sizeof(float));
    if (det == NULL) {
        return NULL;
    }

    float sum = 0.0f;
    for (int col = 0; col < 3; ++col) {
        float minor[4];
        int m = 0;
        for (int row = 1; row < 3; ++row) {
            for (int c = 0; c < 3; ++c) {
                if (c != col) {
                    minor[m++] = A[row * 3 + c];
                }
            }
        }

        float* sub = determinant2x2(minor);
        if (sub == NULL) {
            free(det);
            return NULL;
        }

        float sign = (col % 2 == 0) ? 1.0f : -1.0f;
        sum += sign * A[col] * (*sub);
        free(sub);
    }

    *det = sum;
    return det;
}

/* Adjugate (transposed cofactor matrix) of a 3x3 row-major matrix. */
float* adjoint(float* A)
{
    if (A == NULL) {
        return NULL;
    }

    float* adj = (float*)malloc(9 * sizeof(float));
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
                        minor[m++] = A[row * 3 + col];
                    }
                }
            }

            float* sub = determinant2x2(minor);
            if (sub == NULL) {
                free(adj);
                return NULL;
            }

            /* Transpose the cofactor into adj[j][i]. */
            float sign = ((i + j) % 2 == 0) ? 1.0f : -1.0f;
            adj[j * 3 + i] = sign * (*sub);
            free(sub);
        }
    }

    return adj;
}

/* Multiply two 3x3 row-major matrices. */
float* matrixMultiply3x3(float* A, float* B)
{
    if (A == NULL || B == NULL) {
        return NULL;
    }

    float* result = (float*)malloc(9 * sizeof(float));
    if (result == NULL) {
        return NULL;
    }

    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            float sum = 0.0f;
            for (int k = 0; k < 3; ++k) {
                sum += A[i * 3 + k] * B[k * 3 + j];
            }
            result[i * 3 + j] = sum;
        }
    }

    return result;
}

/* Inverse of a 3x3 matrix using determinant3x3 and adjoint; NULL if singular. */
float* inverseMatrix3x3(float* A, int rows, int cols)
{
    if (A == NULL || rows != 3 || cols != 3) {
        return NULL;
    }

    float* det = determinant3x3(A);
    if (det == NULL) {
        return NULL;
    }
    if (fabsf(*det) < 1e-6f) {
        free(det);
        return NULL;
    }

    float* adj = adjoint(A);
    if (adj == NULL) {
        free(det);
        return NULL;
    }

    float invDet = 1.0f / (*det);
    free(det);

    for (int i = 0; i < 9; ++i) {
        adj[i] *= invDet;
    }

    return adj;
}
