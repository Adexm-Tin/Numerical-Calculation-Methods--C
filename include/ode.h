/**
 *This file name stands for Ordinary Differential Equation
 *Used for solving ordinary differential equations numerically
 */

typedef double (*odefunc)(double x, double y);               // Right-hand-side function of a first-order ODE (bivariate)
typedef double (*odefunc3)(double x, double y, double dy);   // Right-hand-side function of a second-order ODE (ternary)
typedef double (*func1D)(double);                            // Define a univariate function pointer type, used to pass p(x), q(x), r(x)

/**
  * @brief Forward Euler method
  * @param f Function to be solved, dy/dx (bivariate function)
  * @param x0 x-coordinate of the initial point
  * @param y0 y-coordinate of the initial point
  * @param X Upper bound of the solution domain
  * @param N Number of nodes
  * @return Approximate value at X
  */
double forward_euler(odefunc f, double x0, double y0, double X, int N);

/**
  * @brief Explicit Euler method
  * @param f Function to be solved, dy/dx (bivariate function)
  * @param x0 x-coordinate of the initial point
  * @param y0 y-coordinate of the initial point
  * @param X Upper bound of the solution domain
  * @param N Number of nodes
  * @param x_out Output array of x-coordinates
  * @param y_out Output array of y-coordinates
  */
void euler_explicit(odefunc f, double x0, double y0, double X, int N, double *x_out, double *y_out);

/**
  * @brief Initial guess for the implicit Euler method
  * @param f Function to be solved, dy/dx (bivariate function)
  * @param x_next x-coordinate of the initial point
  * @param y_cur y-coordinate of the initial point
  * @param h Step size
  * @param tol Tolerance limit
  * @param maxit Maximum number of iterations
  * @return Updated best predicted y-coordinate value
  */
double euler_implicit_step(odefunc f, double x_next, double y_cur, double h, double tol, double maxit);

/**
  * @brief Implicit Euler method
  * @param f Function to be solved, dy/dx (bivariate function)
  * @param x0 x-coordinate of the initial point
  * @param y0 y-coordinate of the initial point
  * @param X Upper bound of the solution domain
  * @param N Number of nodes
  * @param x_out Output array of x-coordinates
  * @param y_out Output array of y-coordinates
  * @param tol Tolerance limit
  * @param maxit Maximum number of iterations
  */
void euler_implicit(odefunc f, double x0, double y0, double X, int N, 
                    double *x_out, double *y_out, double tol, double maxit);

/**
  * @brief Improved Euler method
  * @param f Function to be solved, dy/dx (bivariate function)
  * @param x0 x-coordinate of the initial point
  * @param y0 y-coordinate of the initial point
  * @param X Upper bound of the solution domain
  * @param N Number of nodes
  * @param x_out Output array of x-coordinates
  * @param y_out Output array of y-coordinates
  */
void euler_heun(odefunc f, double x0, double y0, double X, int N, double *x_out, double *y_out);

/**
  * @brief Second-order Runge-Kutta method (midpoint method)
  * @param f Function to be solved, dy/dx (bivariate function)
  * @param x0 x-coordinate of the initial point
  * @param y0 y-coordinate of the initial point
  * @param X Upper bound of the solution domain
  * @param N Number of nodes
  * @param x_out Output array of x-coordinates
  * @param y_out Output array of y-coordinates
  */
void runge_kutta_sec_mid(odefunc f, double x0, double y0, double X, int N, double *x_out, double *y_out);

/**
  * @brief Second-order Runge-Kutta method (improved Euler method)
  * @param f Function to be solved, dy/dx (bivariate function)
  * @param x0 x-coordinate of the initial point
  * @param y0 y-coordinate of the initial point
  * @param X Upper bound of the solution domain
  * @param N Number of nodes
  * @param x_out Output array of x-coordinates
  * @param y_out Output array of y-coordinates
  */
void runge_kutta_sec_heun(odefunc f, double x0, double y0, double X, int N, double *x_out, double *y_out);

/**
  * @brief Classical 4th-order Runge-Kutta method
  * @param f Function to be solved, dy/dx (bivariate function)
  * @param x0 x-coordinate of the initial point
  * @param y0 y-coordinate of the initial point
  * @param X Upper bound of the solution domain
  * @param N Number of nodes
  * @param x_out Output array of x-coordinates
  * @param y_out Output array of y-coordinates
  */
void RK4(odefunc f, double x0, double y0, double X, int N, double *x_out, double *y_out);

/**
  * @brief Adams-Bashforth method
  * @param f Function to be solved, dy/dx (bivariate function)
  * @param x0 x-coordinate of the initial point
  * @param y0 y-coordinate of the initial point
  * @param X Upper bound of the solution domain
  * @param N Number of nodes
  * @param k Number of steps (2 to 4)
  * @param x_out Output array of x-coordinates
  * @param y_out Output array of y-coordinates
  */
void adams_bashforth(odefunc f, double x0, double y0, double X, int N, int k, double *x_out, double *y_out);

/**
  * @brief Adams-Moulton method
  * @param f Function to be solved, dy/dx (bivariate function)
  * @param x0 x-coordinate of the initial point
  * @param y0 y-coordinate of the initial point
  * @param X Upper bound of the solution domain
  * @param N Number of nodes
  * @param k Number of steps (2 to 4)
  * @param x_out Output array of x-coordinates
  * @param y_out Output array of y-coordinates
  */
void adams_moulton(odefunc f, double x0, double y0, double X, int N, int k, double *x_out, double *y_out);

/**
  * @brief AB4-AM4 predictor-corrector method
  * @param f Function to be solved, dy/dx (bivariate function)
  * @param x0 x-coordinate of the initial point
  * @param y0 y-coordinate of the initial point
  * @param X Upper bound of the solution domain
  * @param N Number of nodes
  * @param x_out Output array of x-coordinates
  * @param y_out Output array of y-coordinates
  */
void pc_ab4_am4(odefunc f, double x0, double y0, double X, int N, double *x_out, double *y_out);

/**
  * @brief Linear shooting method for ODE boundary value problems
  * @param f1 Right-hand-side function of the full equation y'' = p(x)y' + q(x)y + r(x)
  * @param f2 Right-hand-side function of the homogeneous equation y'' = p(x)y' + q(x)y
  * @param a Lower bound of the solution domain
  * @param b Upper bound of the solution domain
  * @param alpha Left boundary condition y(a) = alpha
  * @param beta Right boundary condition y(b) = beta
  * @param N Number of intervals
  * @param x_out Output array of x-coordinates
  * @param y_out Output array of y-coordinates
  */
void shooting_linear(odefunc3 f1, odefunc3 f2, double a, double b, double alpha, double beta, 
                     int N, double *x_out, double *y_out);

/**
  * @brief Nonlinear shooting method for ODE boundary value problems (using secant iteration)
  * @param f Right-hand-side function of the full equation y'' = f(x, y, y')
  * @param a Lower bound of the solution domain
  * @param b Upper bound of the solution domain
  * @param alpha Left boundary condition y(a) = alpha
  * @param beta Right boundary condition y(b) = beta
  * @param N Number of intervals
  * @param t0 Initial slope guess 1
  * @param t1 Initial slope guess 2
  * @param tol Convergence tolerance for iteration
  * @param max_iter Maximum number of iterations
  * @param x_out Output array of x-coordinates
  * @param y_out Output array of y-coordinates
  */
void shooting_nonlinear(odefunc3 f, double a, double b, double alpha, double beta, int N, 
                        double t0, double t1, double tol, int max_iter, 
                        double *x_out, double *y_out);

/**
  * @brief Finite difference method for linear boundary value problems (BVP) (using the Thomas algorithm to solve the tridiagonal system)
  * @param p The p(x) function in the equation y'' = p(x)y' + q(x)y + r(x)
  * @param q The q(x) function in the equation y'' = p(x)y' + q(x)y + r(x)
  * @param r The r(x) function in the equation y'' = p(x)y' + q(x)y + r(x)
  * @param a Lower bound of the solution domain
  * @param b Upper bound of the solution domain
  * @param alpha Left boundary condition y(a) = alpha
  * @param beta Right boundary condition y(b) = beta
  * @param N Number of intervals
  * @param x_out Output array of x-coordinates (size N+1)
  * @param y_out Output array of y-coordinates (size N+1)
  */
void linear_bvp_fd(func1D p, func1D q, func1D r, double a, double b, double alpha, double beta, 
                   int N, double *x_out, double *y_out);