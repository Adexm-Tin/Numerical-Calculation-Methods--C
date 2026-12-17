#include "quad.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

/**
  * @brief Trapezoidal rule for numerical integration
  * @param f Function to be integrated
  * @param a Lower bound of the integration domain
  * @param b Upper bound of the integration domain
  * @return Integral value
  */
double trapezoidal(funct f, double a, double b){
    if(a >= b){
        printf("Error: a should smaller than b.\n");
        return NAN;
    }
  
    double h = (b - a) / 2.0;
    return h * (f(a) + f(b));
}

/**
  * @brief Simpson's rule for numerical integration
  * @param f Function to be integrated
  * @param a Lower bound of the integration domain
  * @param b Upper bound of the integration domain
  * @return Integral value
  */
double simpson(funct f, double a, double b){
    if(a >= b){
        printf("Error: a should smaller than b.\n");
        return NAN;
    }
  
    double h = (b - a) / 6.0;
    return h * (f(a) + 4.0 * f((a + b) / 2.0) + f(b));
}

/**
  * @brief Composite trapezoidal rule for numerical integration
  * @param f Function to be integrated
  * @param a Lower bound of the integration domain
  * @param b Upper bound of the integration domain
  * @param n Number of subintervals
  * @return Integral value
  */
double com_trapezoidal(funct f, double a, double b, int n){
    if(a >= b){
        printf("Error: a should smaller than b.\n");
        return NAN;
    }

    if(n < 0){
        printf("Error: n should be greater than 0.\n");
        return NAN;
    }
  
    double sum = (f(a) + f(b)) / 2.0;
    double h = (b - a) / n;

    for(int i = 1; i < n; i++){
        sum += f(a + i * h);
    }

    return h * sum;
}

/**
  * @brief Composite Simpson's rule for numerical integration
  * @param f Function to be integrated
  * @param a Lower bound of the integration domain
  * @param b Upper bound of the integration domain
  * @param n Number of subintervals
  * @return Integral value
  */
double com_simpson(funct f, double a, double b, int n){
    if(a >= b){
        printf("Error: a should smaller than b.\n");
        return NAN;
    }

    if(n < 0){
        printf("Error: n should be greater than 0.\n");
        return NAN;
    }

    if((n % 2) == 1){
        n += 1;
    }

    double h = (b - a) / n;
    double sum = f(a) + f(b);
    double T_odd = 0.0;
    double T_even = 0.0;

    for(int i = 1; i < n; i += 2){
        T_odd += 4.0 * f(a + i * h);
    }
    for(int i = 2; i < n - 1; i += 2){
        T_even += 2.0 * f(a + i * h);
    }

    sum += T_odd + T_even;

    return sum * h / 3.0;
}

/**
  * @brief Romberg integration
  * @param f Function to be integrated
  * @param a Lower bound of the integration domain
  * @param b Upper bound of the integration domain
  * @param tol Tolerance limit
  * @param kmax Maximum number of extrapolation levels, should be <= 30 to avoid overflow
  * @return Integral value
  */
double romberg(funct f, double a, double b, double tol, int kmax) {
    if (f == NULL) {
        printf("Error: f is NULL.\n");
        return NAN;
    }
    if (a >= b) {
        printf("Error: a should smaller than b.\n");
        return NAN;
    }
    if (kmax < 1 || kmax > 30) {
        printf("Error: kmax should be at [1, 30].\n");
        return NAN;
    }
    if (tol <= 0) {
        printf("Error: tol should be positive.\n");
        return NAN;
    }

    double h = b - a;
    double result = NAN;

    double** T = (double**)malloc((size_t)kmax * sizeof(double*));
    if (T == NULL) {
        printf("Error: malloc failed.\n");
        return NAN;
    }

    for (int m = 0; m < kmax; m++) {
        T[m] = (double*)malloc((size_t)(m + 1) * sizeof(double));
        if (T[m] == NULL) {
            printf("Error: malloc failed.\n");
            for (int j = 0; j < m; j++) {
                free(T[j]);
            }
            free(T);
            return NAN;
        }
    }

    T[0][0] = (f(a) + f(b)) * h / 2.0;
    result = T[0][0];

    for (int m = 1; m < kmax; m++) {
        double hm = h / pow(2.0, m);
        double sum = 0.0;

        for (int i = 1; i <= (1 << (m - 1)); i++) {
            sum += f(a + (2 * i - 1) * hm);
        }
        T[m][0] = T[m - 1][0] / 2.0 + hm * sum;

        for (int k = 1; k <= m; k++) {
            double p4 = pow(4.0, k);
            T[m][k] = (p4 * T[m][k - 1] - T[m - 1][k - 1]) / (p4 - 1.0);
        }

        result = T[m][m];

        if (fabs(T[m][m] - T[m - 1][m - 1]) < tol) {
            break;
        }
    }

    for (int m = 0; m < kmax; m++) {
        free(T[m]);
    }
    free(T);

    return result;
}

/**
  * @brief Gauss-Legendre quadrature
  * @param f Function to be integrated
  * @param a Lower bound of the integration domain
  * @param b Upper bound of the integration domain
  * @param n Number of nodes (only 1, 2, 3, 4 supported)
  * @return Integral value
  */
// Table of node values
const double x_table[4][4] = {
    {0.0},                                         // n=1
    {-0.57735026918963, 0.57735026918963},         // n=2
    {0.0, -0.77459666924148, 0.77459666924148},    // n=3
    {-0.86113631159405, -0.33998104358486, 
      0.33998104561484,  0.86113631159405}         // n=4
};
// Table of weights
const double A_table[4][4] = {
    {2.0},
    {1.0, 1.0},
    {0.88888888888889, 0.55555555555556, 0.55555555555556},
    {0.34785484513745, 0.65214515486255, 
     0.65214515486255, 0.34785484513745}
};
double gauss_legendre(funct f, double a, double b, int n){
    if(a >= b){
        printf("Error: a should smaller than b.\n");
        return NAN;
    }
    
    if(n < 1 || n > 4){
        printf("Error: n must be 1, 2, 3 or 4.\n");
        return NAN;
    }
    
    double x[4];
    double I = 0.0;
    double mid = (a + b) / 2.0;
    double half_len = (b - a) / 2.0;
    for(int i = 0; i < n; i++){
        x[i] = mid + half_len * x_table[n - 1][i];
        I += A_table[n - 1][i] * f(x[i]);
    }

    return half_len * I;
}

/**
  * @brief Recursive function for adaptive Simpson integration
  * @param f Function to be integrated
  * @param a Lower bound of the integration domain
  * @param b Upper bound of the integration domain
  * @param tol Tolerance limit
  * @param depth Iteration depth
  * @param dmax Maximum recursion depth
  * @return Integral value
  */
double adaptive_simpson_recursive(funct f, double a, double b, double tol, 
                                  int depth, int dmax){
    double mid = a + (b - a) / 2.0;
    double Sab = simpson(f, a, b),
           Sam = simpson(f, a, mid),
           Smb = simpson(f, mid, b);

    double err_diff = Sam + Smb - Sab;
    double err = fabs(err_diff);

    if(err < 15 * tol){
        return Sam + Smb + err_diff / 15.0;
    }

    if(depth >= dmax){
        static int warned = 0;
        if(!warned) {
            printf("Warning: Max depth reached.\n");
            warned = 1;
        }
        return Sam + Smb + err_diff / 15.0;
    }

    double left  = adaptive_simpson_recursive(f, a, mid, tol / 2.0, depth + 1, dmax);
    double right = adaptive_simpson_recursive(f, mid, b, tol / 2.0, depth + 1, dmax);
    
    return left + right;
}

/**
  * @brief Adaptive Simpson integration
  * @param f Function to be integrated
  * @param a Lower bound of the integration domain
  * @param b Upper bound of the integration domain
  * @param tol Tolerance limit
  * @param dmax Maximum iteration depth
  * @return Integral value
  */
double adaptive_simpson(funct f, double a, double b, double tol, int dmax){
    if (f == NULL) {
        printf("Error: Function pointer is NULL.\n");
        return NAN;
    }
    if(tol <= 0){
        printf("Error: tol should be positive.\n");
        return NAN;
    }
    if(a == b) return 0.0;
    if(a > b){
        return -adaptive_simpson_recursive(f, b, a, tol, 0, dmax);
    }

    return adaptive_simpson_recursive(f, a, b, tol, 0, dmax);
}