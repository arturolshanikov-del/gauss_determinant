#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#define EPSILON 1e-10
double gauss_determinant(double** mat, int n) {
    double** ar = (double**)malloc(n * sizeof(double*));
    for (int i = 0; i < n; i++) {
        ar[i] = (double*)malloc(n * sizeof(double));
        for (int j = 0; j < n; j++) {
            ar[i][j] = mat[i][j];
        }
    }
    double det = 1.0;
    int swap = 0;
    for (int i = 0; i < n; i++) {
        int max_row = i;
        double max_val = fabs(ar[i][i]);
        for (int k = i + 1; k < n; k++) {
            if (fabs(ar[k][i]) > max_val) {
                max_val = fabs(ar[k][i]);
                max_row = k;
            }
        }
        if (max_val < EPSILON) {
            for (int k = 0; k < n; k++) {
                free(ar[k]);
            }
            free(ar);
            return 0.0;
        }
        if (max_row != i) {
            double* temp_row = ar[i];
            ar[i] = ar[max_row];
            ar[max_row] = temp_row;
            swap++;
        }
        det *= ar[i][i];
        for (int j = i + 1; j < n; j++) {
            double idx = ar[j][i] / ar[i][i];
            for (int k = i + 1; k < n; k++) {
                ar[j][k] -= idx * ar[i][k];
            }
        }
    }
    if (swap % 2 == 1) {
        det = -det;
    }
    for (int i = 0; i < n; i++) {
        free(ar[i]);
    }
    free(ar);
    return det;
}
int main(void) {
    int n;
    printf("Введите размерность матрицы: ");
    if (scanf("%d", &n) != 1 || n <= 0) {
        printf("Ошибка");
        return 1;
    }
    double** mat = (double**)malloc(n * sizeof(double*));
    for (int i = 0; i < n; i++) {
        mat[i] = (double*)malloc(n * sizeof(double));
    }
    printf("Введите элементы матрицы (%d x %d):\n", n, n);
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            if (scanf("%lf", &mat[i][j]) != 1) {
                printf("Ошибка");
                for (int k = 0; k <= i; k++) {
                    free(mat[k]);
                }
                free(mat);
                return 1;
            }
        }
    }
    printf("Введенная матрица:\n");
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            printf("%10.3f ", mat[i][j]);
        }
        printf("\n");
    }
    double det = gauss_determinant(mat, n);
    printf("Определитель = %f\n", det);
    for (int i = 0; i < n; i++) {
        free(mat[i]);
    }
    free(mat);
    return 0;
}

