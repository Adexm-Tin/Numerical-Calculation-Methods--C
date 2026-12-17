#include "nsne.h"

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
double bisection(Func f, Func df, double a, double b, double tol, int maxit){
    double fa = f(a), fb = f(b);
    double c, fc;
    if (fa * fb > 0.0) {
        printf("Error: f(a) and f(b) must have opposite symbol.\n");
        return NAN;
    }

    for (int i = 0; i < maxit; i++) {
        c = (a + b) / 2.0;
        fc = f(c);

        if (fc == 0.0 || ((b - a) / 2.0 < tol)) return c;
        else if (fc * fa < 0.0) { b = c; fb = fc; }
        else if (fc * fb < 0.0) { a = c; fa = fc; }
    }

    printf("The maximum number of iterations has been reached.\n");
    return c;
}

/**
 * @brief Fixed-point method for solving nonlinear equations numerically
 * @param phi Iteration function
 * @param x0 Initial guess
 * @param tol Tolerance range
 * @param maxit Number of iterations
 * @return Root found by the fixed-point method
 */
double fixed_point(Func phi, double x0, double tol, int maxit){
    double x1;
    for (int i = 0; i < maxit; i++){
        x1 = phi(x0);
        if (fabs(x1 - x0) < tol) return x1;
        x0 = x1;
    }

    printf("The maximum number of iterations has been reached.\n");
    return x0;
}

/**
 * @brief Fixed-point method with Aitken acceleration for solving nonlinear equations numerically
 * @param phi Iteration function
 * @param x0 Initial guess
 * @param tol Tolerance range
 * @param maxit Number of iterations
 * @return Root found by the fixed-point method with Aitken acceleration
 */
double Aitken_fixed_point(Func phi, double x0, double tol, int maxit){
    double x = x0;
    double x1 = phi(x), x2 = phi(x1);
    double x_new;

    if (fabs(x2 - x1) < tol) return x2;

    for (int i = 0; i < maxit; i++) {
        x_new = x - pow((x1 - x), 2) / (x2 - 2 * x1 + x);
        if (fabs(x_new - x) < tol) return x_new;
        x = x_new;
    }

    printf("The maximum number of iterations has been reached.\n");
    return x;
}

/**
 * @brief Fixed-point method with Steffensen acceleration for solving nonlinear equations numerically
 * @param phi Iteration function
 * @param x0 Initial guess
 * @param tol Tolerance range
 * @param maxit Number of iterations
 * @return Root found by the fixed-point method with Steffensen acceleration
 */
double Steffensen_fixed_point(Func phi, double x0, double tol, int maxit){
    double x = phi(x0);
    double y, z;
    double x_new;

    for (int i = 0; i < maxit; i++){
        y = phi(x);
        z = phi(y);
        
        x_new = x - pow((y - x), 2) / (z - 2 * y + x);
        if (fabs(x_new - x) < tol) return x_new;
        x = x_new;
    }
    
    printf("The maximum number of iterations has been reached.\n");
    return x;
}

/**
 * @brief Newton's method for solving nonlinear equations numerically
 * @param f Function whose root is sought
 * @param df Derivative of the function whose root is sought
 * @param x0 Initial guess
 * @param tol Tolerance range
 * @param maxit Number of iterations
 * @return Root found by Newton's method
 */
double newton(Func f, Func df, double x0, double tol, int maxit){
    double x = x0;
    double fx, dfx;

    for (int i = 0; i < maxit; i++){
        fx = f(x);
        dfx = df(x);
        
        if (dfx < 1e-14){
            printf("Error: The derivative is too small.\n");
            return NAN;
        }

        double x_new = x - fx / dfx;
        if (fabs(x_new - x) < tol) return x_new;
        x = x_new;
    }

    printf("The maximum number of iterations has been reached.\n");
    return x;
}

/**
 * @brief Secant method for solving nonlinear equations numerically
 * @param f Function whose root is sought
 * @param x0 Initial guess 0
 * @param x1 Initial guess 1
 * @param tol Tolerance range
 * @param maxit Number of iterations
 * @return Root found by the secant method
 */
double newton_secant(Func f, double x0, double x1, double tol, int maxit){
    for (int i = 0; i < maxit; i++){
        double f0 = f(x0), f1 = f(x1);
        
        if (fabs(f1 - f0) < 1e-14){
            printf("Error: The difference is too small.\n");
            return NAN;
        }

        double x_new = x1 - f1 * (x1 - x0) / (f1 - f0);
        if (fabs(x_new - x1) < tol) return x_new;

        x0 = x1;
        x1 = x_new;
    }

    printf("The maximum number of iterations has been reached.\n");
    return x1;
}

/**
 * @brief Simplified Newton's method for solving nonlinear equations numerically
 * @param f Function whose root is sought
 * @param df Derivative of the function whose root is sought
 * @param x0 Initial guess
 * @param tol Tolerance range
 * @param maxit Number of iterations
 * @return Root found by the simplified Newton's method
 */
double newton_simplify(Func f, Func df, double x0, double tol, int maxit){
    double x = x0, fx = f(x0), dfx = df(x0);
    double x_new;
    for (int i = 0; i < maxit; i++){
        x_new = x - fx / dfx;

        if (fabs(x_new - x) < tol) return x_new;

        x = x_new;
        fx = f(x);
    }

    printf("The maximum number of iterations has been reached.\n");
    return x;
}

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
double newton_multiple(Func f, Func df, Func u, Func du, double x0, double tol, int maxit, int num){
    double x = x0;
    double fx, dfx;
    double ux, dux;

    if (num != 0){
        for (int i = 0; i < maxit; i++) {
            fx = f(x);
            dfx = df(x);
            if (dfx < 1e-20) {
                printf("Error: The derivative is too small.\n");
                return NAN;
            }

            double x_new = x - num * fx / dfx;
            if (fabs(x_new - x) < tol) return x_new;
            x = x_new;
        }

        printf("The maximum number of iterations has been reached.\n");
        return x;
    }
    else {
        for (int i = 0; i < maxit; i++) {
            ux = u(x);
            dux = du(x);

            if (dux < 1e-14) {
                printf("Error: The derivative is too small.\n");
                return NAN;
            }

            double x_new = x - ux / dux;
            if (fabs(x_new - x) < tol) return x_new;
            x = x_new;
        }

        printf("The maximum number of iterations has been reached.\n");
        return x;
    }

    return x;
}
