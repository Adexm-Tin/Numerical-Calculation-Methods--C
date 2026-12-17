/**
 * This file name stands for Numerical Differentiation
 * Used for numerical differentiation
 */

#ifndef DIFF_H__
#define DIFF_H__

// Define a pointer to a univariate function
typedef double (*func)(double x);
// Define a pointer to a bivariate function
typedef double (*func2)(double x, double y);

/**
  * @brief Compute the forward-difference numerical derivative
  * @param f Function to be differentiated (function pointer)
  * @param x0 Target point
  * @param h Step size
  * @return Forward-difference numerical derivative
  */
double forward_diff(func f, double x0, double h);

/**
  * @brief Compute the backward-difference numerical derivative
  * @param f Function to be differentiated (function pointer)
  * @param x0 Target point
  * @param h Step size
  * @return Backward-difference numerical derivative
  */
double backward_diff(func f, double x0, double h);

/**
  * @brief Compute the central-difference numerical derivative
  * @param f Function to be differentiated (function pointer)
  * @param x0 Target point
  * @param h Step size
  * @return Central-difference numerical derivative
  */
double central_diff(func f, double x0, double h);

/**
  * @brief Richardson extrapolation for numerical differentiation
  * @param f Function to be differentiated (function pointer)
  * @param x0 Target point
  * @param h Initial step size
  * @param k Number of extrapolation levels
  * @return Central-difference numerical derivative
  */
double richardson_extrapolation(func f, double x0, double h, int k);

/**
  * @brief Compute the second derivative
  * @param f Function to be differentiated (function pointer)
  * @param x0 Target point
  * @param h Step size
  * @return Second derivative value
  */
double second_derivative(func f, double x0, double h);

/**
  * @brief Compute the partial derivative of a bivariate function
  * @param f Function whose partial derivative is sought (function pointer)
  * @param x0 x-coordinate of the target point
  * @param y0 y-coordinate of the target point
  * @param h Step size in the x-direction
  * @param k Step size in the y-direction
  * @return Partial derivative value
  */
double partial_derivative(func2 f, double x0, double y0, double h, double k);

/**
  * @brief Compute the non-uniform first derivative
  * @param f Function whose derivative is sought (function pointer)
  * @param x0 Node 1
  * @param x1 Node 2 (target point)
  * @param x2 Node 3
  * @return Non-uniform first derivative value
  * @note The three nodes must satisfy x0 < x1 < x2
  */
double non_first_derivative(func f, double x0, double x1, double x2);

/**
  * @brief Compute the non-uniform second derivative
  * @param f Function whose derivative is sought (function pointer)
  * @param x0 Node 1
  * @param x1 Node 2 (target point)
  * @param x2 Node 3
  * @return Non-uniform second derivative value
  * @note The three nodes must satisfy x0 < x1 < x2
  */
double non_second_derivative(func f, double x0, double x1, double x2);

#endif