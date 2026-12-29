#include "matrixOp.h"
#include <stdio.h>
#include <stdlib.h>



float* MatrixTranspose(float* matrix, int rows, int cols)
{
    float* result = (float*)malloc(rows * cols * sizeof(float));
    if (result == NULL) {
        // Handle memory allocation failure
        return NULL;
    }

    for (int i = 0; i < rows; i++) {
        for (int j = 0; j < cols; j++) {
            result[j * rows + i] = matrix[i * cols + j];
        }
    }

    return result;
}

float* MatrixAddition(float* matrixA, float* matrixB, int rows, int cols)
{
    float* result = (float*)malloc(rows * cols * sizeof(float));
    if (result == NULL) {
        // Handle memory allocation failure
        return NULL;
    }

    for (int i = 0; i < rows; i++) {
        for (int j = 0; j < cols; j++) {
            result[i * cols + j] = matrixA[i * cols + j] + matrixB[i * cols + j];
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

float* MatrixMultiplication(float* matrixA, float* matrixB, int rowsA, int colsA, int rowsB, int colsB)
{
    if (matrixA == NULL || matrixB == NULL || colsA != rowsB ||
        rowsA <= 0 || colsA <= 0 || rowsB <= 0 || colsB <= 0) {
        return NULL;
    }

    size_t rows = (size_t)rowsA;
    size_t inner = (size_t)colsA;   /* == rowsB */
    size_t cols = (size_t)colsB;
    float* result = (float*)malloc(rows * cols * sizeof(float));
    if (result == NULL) {
        return NULL;
    }

    for (size_t i = 0; i < rows; i++) {
        for (size_t j = 0; j < cols; j++) {
            float sum = 0.0f;
            for (size_t k = 0; k < inner; k++) {
                sum += matrixA[i * inner + k] * matrixB[k * cols + j];
            }
            result[i * cols + j] = sum;
        }
    }

    return result;
}