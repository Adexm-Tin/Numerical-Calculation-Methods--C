/**
 * This file name stands for Interpolation and Polynomial Approximation Methods
 * Used for interpolation and polynomial approximation
 */
#ifndef IPAM_H__
#define IPAM_H__

#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/**
  * @brief Compute the Lagrange interpolation at the target point
  * @param *x Array of x-coordinates of known points (node x-coordinates)
  * @param *y Array of y-coordinates of known points (node y-coordinates)
  * @param n Number of nodes
  * @param x_target x-coordinate of the target point
  * @return Lagrange interpolation at the target point
  */
double lagrange_interpolation(const double *x, const double *y, int n, double x_target);

/**
  * @brief Compute the divided-difference table for Newton interpolation
  * @param *x Array of x-coordinates of known points (node x-coordinates)
  *           Should be a strictly increasing array
  * @param *y Array of y-coordinates of known points (node y-coordinates)
  * @param **coff Divided-difference table
  * @param n Number of nodes
  * @return 1 on success, 0 otherwise
  */
int newton_coff(const double *x, const double *y, double **coff, int n);

/**
  * @brief Compute the Newton interpolation at the target point
  * @param *x Array of x-coordinates of known points (node x-coordinates)
  * @param **coff Divided-difference table
  * @param n Number of nodes
  * @param x_target x-coordinate of the target point
  * @return Newton interpolation at the target point
  */
double newton_interpolation(const double *x, double **coff, int n, double x_target);

/**
  * @brief Compute the piecewise linear interpolation at the target point
  * @param *x Array of x-coordinates of known points (node x-coordinates)
  *           Should be a strictly increasing array
  * @param *y Array of y-coordinates of known points (node y-coordinates)
  * @param n Number of nodes (n must be greater than or equal to 2)
  * @param x_target x-coordinate of the target point
  * @return Piecewise linear interpolation at the target point
  */
double piecelin_interpolation(const double *x, const double *y, int n, double x_target);

/**
  * @brief Compute the piecewise cubic Hermite interpolation at the target point
  * @param *x Array of x-coordinates of known points (node x-coordinates)
  * @param *y Array of y-coordinates of known points (node y-coordinates)
  * @param *m Array of derivative values at known points (node derivative values)
  * @param n Number of nodes
  * @param x_target x-coordinate of the target point
  * @return Piecewise cubic Hermite interpolation at the target point
  */
double hermite_interpolation(const double *x, const double *y, const double *m, 
                              int n, double x_target);

/**
  * @brief Compute the cubic spline interpolation at the target point (natural boundary conditions)
  * @param *x Array of x-coordinates of known points (node x-coordinates)
  * @param *y Array of y-coordinates of known points (node y-coordinates)
  * @param n Number of nodes
  * @param x_target x-coordinate of the target point
  * @return Cubic spline interpolation at the target point, or NAN on failure
  */
double cubic_spline_interp_natural(const double *x, const double *y, int n, double x_target);

/**
  * @brief Compute the cubic spline interpolation at the target point (clamped-slope boundary conditions)
  * @param *x Array of x-coordinates of known points (node x-coordinates)
  * @param *y Array of y-coordinates of known points (node y-coordinates)
  * @param m0 Derivative value at the left endpoint
  * @param mn Derivative value at the right endpoint
  * @param n Number of nodes
  * @param x_target x-coordinate of the target point
  * @return Cubic spline interpolation at the target point, or NAN on failure
  */
double cubic_spline_interp_slope(const double *x, const double *y, double m0, double mn, 
                                  int n, double x_target);

/**
  * @brief Compute n Chebyshev nodes on the interval [a, b]
  * @param *x Array of x-coordinates of known points
  * @param a Left endpoint of the interval (should be less than b)
  * @param b Right endpoint of the interval
  * @param n Number of nodes (should be greater than or equal to 1)
  */
void chebyshev_nodes(double *x, double a, double b, int n);

/**
  * @brief Compute the numerator and denominator polynomials of the Pade approximant
  * @param *c Taylor coefficients of f(x) at x=0, length m+n+1
  * @param m Order of the numerator polynomial
  * @param n Order of the denominator polynomial
  * @param *p Output, numerator polynomial coefficient array of length m+1 (coefficients of x^k)
  * @param *q Output, denominator polynomial coefficient array of length n+1 (coefficients of x^j)
  * @return 1 on success, 0 on failure
  */
int pade_approximation(const double *c, int m, int n, double *p, double *q);

/**
  * @brief Evaluate the Pade approximant at the target point
  * @param m Order of the numerator polynomial
  * @param n Order of the denominator polynomial
  * @param *p Output, numerator polynomial coefficient array of length m+1 (coefficients of x^k)
  * @param *q Output, denominator polynomial coefficient array of length n+1 (coefficients of x^j)
  * @param x_target x-coordinate of the target point
  * @return Pade approximant value at the target point
  */
double pade_value(int m, int n, double *p, double *q, double x_target);

/**
  * @brief Bilinear interpolation algorithm
  * @param *x Array of x-coordinates, length n
  * @param *y Array of y-coordinates, length n
  * @param *f Array of function values, length n*n
  * @param x_tar x-coordinate of the target point
  * @param y_tar y-coordinate of the target point
  * @param n Number of nodes
  * @return Bilinear interpolation result on success, NAN on failure
  */
 double bilinear_interpolation(const double *x, const double *y, const double *f, double x_tar, double y_tar, int n);

#endif