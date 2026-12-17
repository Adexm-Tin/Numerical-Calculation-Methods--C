/**
 *This file name stands for Numerical Quadrature
 *Used for solving integrals numerically
 */
#ifndef QUAD_H__
#define QUAD_H__

// Define a pointer to a univariate function
typedef double (*funct)(double x);

/**
  * @brief Trapezoidal rule for numerical integration
  * @param f Function to be integrated
  * @param a Lower bound of the integration domain
  * @param b Upper bound of the integration domain
  * @return Integral value
  */
double trapezoidal(funct f, double a, double b);

/**
  * @brief Simpson's rule for numerical integration
  * @param f Function to be integrated
  * @param a Lower bound of the integration domain
  * @param b Upper bound of the integration domain
  * @return Integral value
  */
double simpson(funct f, double a, double b);

/**
  * @brief Composite trapezoidal rule for numerical integration
  * @param f Function to be integrated
  * @param a Lower bound of the integration domain
  * @param b Upper bound of the integration domain
  * @param n Number of subintervals
  * @return Integral value
  */
double com_trapezoidal(funct f, double a, double b, int n);

/**
  * @brief Composite Simpson's rule for numerical integration
  * @param f Function to be integrated
  * @param a Lower bound of the integration domain
  * @param b Upper bound of the integration domain
  * @param n Number of subintervals
  * @return Integral value
  */
double com_simpson(funct f, double a, double b, int n);

/**
  * @brief Romberg integration
  * @param f Function to be integrated
  * @param a Lower bound of the integration domain
  * @param b Upper bound of the integration domain
  * @param tol Tolerance limit
  * @param kmax Maximum number of extrapolation levels, should be <= 30 to avoid overflow
  * @return Integral value
  */
double romberg(funct f, double a, double b, double tol, int kmax);

/**
  * @brief Gauss-Legendre quadrature
  * @param f Function to be integrated
  * @param a Lower bound of the integration domain
  * @param b Upper bound of the integration domain
  * @param n Number of nodes
  * @return Integral value
  */
double gauss_legendre(funct f, double a, double b, int n);

/**
  * @brief Adaptive Simpson integration
  * @param f Function to be integrated
  * @param a Lower bound of the integration domain
  * @param b Upper bound of the integration domain
  * @param tol Tolerance limit
  * @param dmax Maximum iteration depth
  * @return Integral value
  */
double adaptive_simpson(funct f, double a, double b, double tol, int dmax);

#endif