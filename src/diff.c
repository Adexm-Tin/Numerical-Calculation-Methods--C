#include "diff.h"
#include "math.h"
#include "stdio.h"

/**
  * @brief Compute the forward-difference numerical derivative
  * @param f Function to be differentiated (function pointer)
  * @param x0 Target point
  * @param h Step size
  * @return Forward-difference numerical derivative
  */
double forward_diff(func f, double x0, double h){
    return (f(x0 + h) - f(x0)) / h;
}

/**
  * @brief Compute the backward-difference numerical derivative
  * @param f Function to be differentiated (function pointer)
  * @param x0 Target point
  * @param h Step size
  * @return Backward-difference numerical derivative
  */
double backward_diff(func f, double x0, double h){
    return (f(x0) - f(x0 - h)) / h;
}

/**
  * @brief Compute the central-difference numerical derivative
  * @param f Function to be differentiated (function pointer)
  * @param x0 Target point
  * @param h Step size
  * @return Central-difference numerical derivative
  */
double central_diff(func f, double x0, double h){
    return (f(x0 + h) - f(x0 - h)) / 2.0 / h;
}

/**
  * @brief Richardson extrapolation for numerical differentiation
  * @param f Function to be differentiated (function pointer)
  * @param x0 Target point
  * @param h Initial step size
  * @param k Number of extrapolation levels
  * @return Central-difference numerical derivative
  */
double richardson_extrapolation(func f, double x0, double h, int kmax){
    double T[kmax + 1][kmax + 1];
    for(int j = 0; j <= kmax; j++){
        h /= pow(2.0, j);
        T[j][0] = central_diff(f, x0, h);
    }
    for(int k = 1; k <= kmax; k++){
        for(int j = k; j <= kmax; j++){
            double fac = pow(4.0, k);
            T[j][k] = (fac * T[j][k - 1] - T[j - 1][k - 1]) / (fac - 1.0);
        }
    }

    return T[kmax][kmax];
}

/**
  * @brief Compute the second derivative
  * @param f Function to be differentiated (function pointer)
  * @param x0 Target point
  * @param h Step size
  * @return Second derivative value
  */
double second_derivative(func f, double x0, double h){
    return (f(x0 + h) - 2.0 * f(x0) + f(x0 - h)) / (h * h);
}

/**
  * @brief Compute the partial derivative of a bivariate function
  * @param f Function whose partial derivative is sought (function pointer)
  * @param x0 x-coordinate of the target point
  * @param y0 y-coordinate of the target point
  * @param h Step size in the x-direction
  * @param k Step size in the y-direction
  * @return Partial derivative value
  */
double partial_derivative(func2 f, double x0, double y0, double h, double k){
    double F1 = f(x0 + h, y0 + k);
    double F2 = f(x0 + h, y0 - k);
    double F3 = f(x0 - h, y0 + k);
    double F4 = f(x0 - h, y0 - k);

    return (F1 - F2 - F3 + F4) / (4.0 * h * k);
}

/**
  * @brief Compute the non-uniform first derivative
  * @param f Function whose derivative is sought (function pointer)
  * @param x0 Node 1
  * @param x1 Node 2 (target point)
  * @param x2 Node 3
  * @return Non-uniform first derivative value
  * @note The three nodes must satisfy x0 < x1 < x2
  */
double non_first_derivative(func f, double x0, double x1, double x2){
    double h1 = x1 - x0;
    double h2 = x2 - x1;

    double a = - h2 / (h1 * (h1 + h2));
    double c = h1 / (h2 * (h1 + h2));
    double b = - a - c;
    
    double df = a * f(x0) + b * f(x1) + c * f(x2);

    return df;
}

/**
  * @brief Compute the non-uniform second derivative
  * @param f Function whose derivative is sought (function pointer)
  * @param x0 Node 1
  * @param x1 Node 2 (target point)
  * @param x2 Node 3
  * @return Non-uniform second derivative value
  * @note The three nodes must satisfy x0 < x1 < x2
  */
double non_second_derivative(func f, double x0, double x1, double x2){
    double h1 = x1 - x0;
    double h2 = x2 - x1;

    double a = 2.0 / (h1 * (h1 + h2));
    double c = 2.0 / (h2 * (h1 + h2));
    double b = - 2.0 / (h1 * h2);
    
    double d2f = a * f(x0) + b * f(x1) + c * f(x2);

    return d2f;
}