/**
 *This file name stands for Numerical Solutions of Nonlinear Equations
 *Used for solving nonlinear equations numerically
 */

#ifndef NSNE_H__
#define NSNE_H__

#include <stdio.h>
#include <math.h>

typedef double (*Func)(double x);

/**
* @brief Bisection method for solving nonlinear equations numerically
* @param f Function whose root is sought
* @param df Derivative of the function whose root is sought
* @param a Lower bound of the integration domain
* @param b Upper bound of the integration domain
* @param tol Tolerance range
* @param maxit Number of iterations
* @return Root found by the bisection method
*/
double bisection(Func f, Func df, double a, double b, double tol, int maxit);

/**
 * @brief Fixed-point method for solving nonlinear equations numerically
 * @param phi Iteration function
 * @param x0 Initial guess
 * @param tol Tolerance range
 * @param maxit Number of iterations
 * @return Root found by the fixed-point method
 */
double fixed_point(Func phi, double x0, double tol, int maxit);

/**
 * @brief Fixed-point method with Aitken acceleration for solving nonlinear equations numerically
 * @param phi Iteration function
 * @param x0 Initial guess
 * @param tol Tolerance range
 * @param maxit Number of iterations
 * @return Root found by the fixed-point method with Aitken acceleration
 */
double Aitken_fixed_point(Func phi, double x0, double tol, int maxit);

/**
 * @brief Fixed-point method with Steffensen acceleration for solving nonlinear equations numerically
 * @param phi Iteration function
 * @param x0 Initial guess
 * @param tol Tolerance range
 * @param maxit Number of iterations
 * @return Root found by the fixed-point method with Steffensen acceleration
 */
double Steffensen_fixed_point(Func phi, double x0, double tol, int maxit);

/**
 * @brief Newton's method for solving nonlinear equations numerically
 * @param f Function whose root is sought
 * @param df Derivative of the function whose root is sought
 * @param x0 Initial guess
 * @param tol Tolerance range
 * @param maxit Number of iterations
 * @return Root found by Newton's method
 */
double newton(Func f, Func df, double x0, double tol, int maxit);

/**
 * @brief Secant method for solving nonlinear equations numerically
 * @param f Function whose root is sought
 * @param x0 Initial guess 0
 * @param x1 Initial guess 1
 * @param tol Tolerance range
 * @param maxit Number of iterations
 * @return Root found by the secant method
 */
double newton_secant(Func f, double x0, double x1, double tol, int maxit);

/**
 * @brief Simplified Newton's method for solving nonlinear equations numerically
 * @param f Function whose root is sought
 * @param df Derivative of the function whose root is sought
 * @param x0 Initial guess
 * @param tol Tolerance range
 * @param maxit Number of iterations
 * @return Root found by the simplified Newton's method
 */
double newton_simplify(Func f, Func df, double x0, double tol, int maxit);

/**
 * @brief Newton's method for solving nonlinear equations with multiple roots
 * @param f Function whose root is sought
 * @param df Derivative of the function whose root is sought
 * @param u Transformation function
 * @param du Derivative of the transformation function
 * @param x0 Initial guess
 * @param tol Tolerance range
 * @param maxit Number of iterations
 * @param num Multiplicity of the root (0 if unknown)
 * @return Root found by Newton's method
 */
double newton_multiple(Func f, Func df, Func u, Func du, double x0, double tol, int maxit, int num);

#endif
