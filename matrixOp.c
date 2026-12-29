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
    float* result = (float*)malloc(rows * cols * sizeof(float));
    if (result == NULL) {
        // Handle memory allocation failure
        return NULL;
    }

    for (int i = 0; i < rows; i++) {
        for (int j = 0; j < cols; j++) {
            result[i * cols + j] = matrixA[i * cols + j] * matrixB[i * cols + j];
        }
    }

    return result;
}