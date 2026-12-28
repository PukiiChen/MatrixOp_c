#include "matrixOp.h"
#include <stdlib.h>

float* MatrixMultiplication(float* matrixA, float* matrixB, int rowsA, int colsA, int rowsB, int colsB)
{
    if (matrixA == NULL || matrixB == NULL) {
        return NULL;
    }
    if (colsA != rowsB || rowsA <= 0 || colsA <= 0 || rowsB <= 0 || colsB <= 0) {
        return NULL;
    }

    float* result = (float*)malloc((size_t)rowsA * (size_t)colsB * sizeof(float));
    if (result == NULL) {
        return NULL;
    }

    for (int i = 0; i < rowsA; i++) {
        for (int j = 0; j < colsB; j++) {
            float sum = 0.0f;
            for (int k = 0; k < colsA; k++) {
                sum += matrixA[i * colsA + k] * matrixB[k * colsB + j];
            }
            result[i * colsB + j] = sum;
        }
    }

    return result;
}

float* MatrixElementwiseMultiplication(float* matrixA, float* matrixB, int rows, int cols)
{
    if (matrixA == NULL || matrixB == NULL) {
        return NULL;
    }
    if (rows <= 0 || cols <= 0) {
        return NULL;
    }

    float* result = (float*)malloc((size_t)rows * (size_t)cols * sizeof(float));
    if (result == NULL) {
        return NULL;
    }

    for (int i = 0; i < rows * cols; i++) {
        result[i] = matrixA[i] * matrixB[i];
    }

    return result;
}
