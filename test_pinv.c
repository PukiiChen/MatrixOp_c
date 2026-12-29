#include <stdio.h>
#include <stdlib.h>
#include "matrixOp.h"
#include <math.h>

int main(void){
    float matrix[9]={1,0,0,0,2,0,0,0,4};
    float expected[9]={1,0,0,0,0.5,0,0,0,0.25};
    float* result=pseudoInverse(matrix,3,3);

    if(result==NULL){
        printf("pseudoInverse returned NULL\n");
        return 1;
    }

    int pass = 1;

    printf ("pseudoInverse result:\n");
    for(int i=0;i<3;i++){
        for(int j=0;j<3;j++){
            printf("%f ",result[i*3+j]);
            if(fabs(result[i*3+j]-expected[i*3+j])>1e-6){
                pass=0;
            }
        }
        printf("\n");
    }

    if(pass){
        printf("All elements match expected values.\n");
    } else {
        printf("Some elements do not match expected values.\n");
    }

    free(result);
    return 0;
}