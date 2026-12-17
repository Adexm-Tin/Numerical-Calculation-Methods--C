#include "cfit.h"

/**
  * @brief Compute the least-squares fit coefficients
  * @param *x Array of x-coordinates of known points (node x-coordinates)
  * @param *y Array of y-coordinates of known points (node y-coordinates)
  * @param n Number of nodes
  * @param fit Output, least-squares fitting result
  * @return 1 on success, 0 otherwise
  */
int least_squares_fitting(const double *x, const double *y, int n, LeastSquares *fit){
    // Check whether the pointer is null
    if (!x || !y || !fit) {
        printf("Error: null pointer.\n");
        return 0;
    }
    // Check whether n is large enough
    if (n < 2) {
        printf("Error: n < 2.\n");
        return 0;
    }

    double sum_x = 0.0, sum_y = 0.0, ave_x = 0.0, ave_y = 0.0;
    for(int i = 0; i < n; i++){
        sum_x += x[i];
        sum_y += y[i];
    }
    ave_x = sum_x / n;
    ave_y = sum_y / n;

    double Sxx = 0.0, Sxy = 0.0;
    for(int i = 0; i < n; i++){
        Sxy += (x[i] - ave_x) * (y[i] - ave_y);
        Sxx += (x[i] - ave_x) * (x[i] - ave_x);
    }

    if (Sxx < 1e-20){
        printf("Error: all x values are equal.\n");
        return 0;
    }
    

    fit->A = Sxy / Sxx;
    fit->B = ave_y - fit->A * ave_x;

    return 1;
}

/**
  * @brief Compute the power-function fit coefficient for a known exponent
  * @param *x Array of x-coordinates of known points (node x-coordinates)
  * @param *y Array of y-coordinates of known points (node y-coordinates)
  * @param n Number of nodes
  * @param M Known exponent
  * @return Power-function fit coefficient
  */
double power_fit(const double *x, const double *y, int n, double M){
    // Check whether the pointer is null
    if (!x || !y) {
        printf("Error: null pointer.\n");
        return 0;
    }
    // Check whether n is large enough
    if (n < 2) {
        printf("Error: n < 2.\n");
        return 0;
    }

    double P = 0.0, Q = 0.0;
    for(int i = 0; i < n; i++){
        double xM = pow(x[i], M);
        P += xM * y[i];
        Q += xM * xM;
    }

    if(Q == 0){
        printf("Error: Denominator = 0; cannot fit.\n");
    }

    return P / Q;
}

/**
  * @brief Compute coefficients A and C of the exponential fit y=C*exp(Ax)
  * @param *x Array of x-coordinates of known points (node x-coordinates)
  * @param *y Array of y-coordinates of known points (node y-coordinates)
  * @param n Number of nodes
  * @param fit Output, exponential fitting result
  * @return 1 on success, 0 otherwise
  */
int exp_fit(const double *x, const double *y, int n, ExpFit *fit){
    // Check whether the pointer is null
    if (!x || !y || !fit) {
        printf("Error: null pointer.\n");
        return 0;
    }
    for (int i = 0; i < n; i++) {
        if (y[i] <= 0.0) {
            printf("Error: y[%d] = %g <= 0, cannot do exp fit.\n", i, y[i]);
            return 0;
        }
    }
    // Check whether n is large enough
    if (n < 2) {
        printf("Error: n < 2.\n");
        return 0;
    }

    double sx = 0.0, sy = 0.0, sxx = 0.0, sxy = 0.0;
    for(int i = 0; i < n; i++){
        double lny = log(y[i]);
        sx += x[i];
        sy += lny;
        sxx += x[i] * x[i];
        sxy += x[i] * lny;
    }

    double denom = n * sxx - sx * sx;
    if(fabs(denom) < 1e-14){
        printf("Error: Denominator cannot be 0.\n");
        return 0;
    }

    fit->A = (n * sxy - sx * sy) / denom;
    fit->C = exp((sy - fit->A * sx) / n);

    return 1;
}
