#include "matrixOp.h"
#include <stdlib.h>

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
