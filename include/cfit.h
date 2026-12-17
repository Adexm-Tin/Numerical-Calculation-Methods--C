/**
 * This file name stands for Curve Fitting
 * Used for curve fitting
 */

#ifndef CFIT_H__
#define CFIT_H__

#include <math.h>
#include <stdio.h>

/**
  * @brief Compute the coefficients of the least-squares fit y=Ax+B
  * @param *x Array of x-coordinates of known points (node x-coordinates)
  * @param *y Array of y-coordinates of known points (node y-coordinates)
  * @param n Number of nodes
  * @param fit Output, least-squares fitting result
  * @return 1 on success, 0 otherwise
  */
typedef struct {
    double A;   // Slope of the least-squares fit
    double B;   // Intercept of the least-squares fit
} LeastSquares;

int least_squares_fitting(const double *x, const double *y, const int n, LeastSquares *fit);

/**
  * @brief Compute the power-function fit coefficient for a known exponent
  * @param *x Array of x-coordinates of known points (node x-coordinates)
  * @param *y Array of y-coordinates of known points (node y-coordinates)
  * @param n Number of nodes
  * @param M Known exponent
  * @return Power-function fit coefficient
  */
double power_fit(const double *x, const double *y, int n, double M);

/**
  * @brief Compute coefficients A and C of the exponential fit y=C*exp(Ax)
  * @param *x Array of x-coordinates of known points (node x-coordinates)
  * @param *y Array of y-coordinates of known points (node y-coordinates)
  * @param n Number of nodes
  * @param fit Output, exponential fitting result
  * @return 1 on success, 0 otherwise
  */
typedef struct{
  double C;
  double A;
} ExpFit;

int exp_fit(const double *x, const double *y, int n, ExpFit *fit);

#endif