#include <stdio.h>
#include <malloc.h>
#include <math.h>
#include "ode.h"

/**
  * @brief Forward Euler method
  * @param f Function to be solved, dy/dx (bivariate function)
  * @param x0 x-coordinate of the initial point
  * @param y0 y-coordinate of the initial point
  * @param X Upper bound of the solution domain
  * @param N Number of nodes
  * @return Approximate value at X
  */
double forward_euler(odefunc f, double x0, double y0, double X, int N){
    if(N <= 0){
        printf("Error: N must > 0.\n");
        return NAN;
    }
    if(X <= x0){
        printf("Error: X should > x0.\n");
        return NAN;
    }

    double h = (X - x0) / N;
    double x = x0, y = y0;

    for(int i = 0; i < N; i++){
        y += h * f(x, y);
        x += h;
    }

    return y;
}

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
void euler_explicit(odefunc f, double x0, double y0, double X, int N, double *x_out, double *y_out){
    if(N <= 0){
        printf("Error: N must > 0.\n");
        return;
    }
    if(X <= x0){
        printf("Error: X should > x0.\n");
        return;
    }
    if(!f || !x_out || !y_out){
        printf("Error: null pointer.\n");
        return;
    }

    double h = (X - x0) / N;
    double x = x0, y = y0;
    x_out[0] = x0; y_out[0] = y0;

    for(int i = 0; i < N; i++){
        y += h * f(x, y); y_out[i + 1] = y;
        x += h; x_out[i + 1] = x;
    }
}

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
double euler_implicit_step(odefunc f, double x_next, double y_cur, double h, double tol, double maxit){
    double y_new = y_cur;

    for(int i = 0; i < maxit; i++){
        double y_old = y_new;
        y_new = y_cur + h * f(x_next, y_new);
        if(fabs(y_new - y_old) < tol) break;
    }

    return y_new;
}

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
                    double *x_out, double *y_out, double tol, double maxit){
    if(N <= 0){
        printf("Error: N must > 0.\n");
        return;
    }
    if(X <= x0){
        printf("Error: X should > x0.\n");
        return;
    }
    if(!f || !x_out || !y_out){
        printf("Error: null pointer.\n");
        return;
    }
    
    double h = (X - x0) / N;
    double x = x0, y = y0;

    x_out[0] = x0; y_out[0] = y0;
    for(int i = 0; i < N; i++){
        double x_next = x + h;
        y = euler_implicit_step(f, x_next, y, h, tol, maxit);
        x = x_next;
        x_out[i + 1] = x;
        y_out[i + 1] = y;
    }
}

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
void euler_heun(odefunc f, double x0, double y0, double X, int N, double *x_out, double *y_out){
    if(N <= 0){
        printf("Error: N must > 0.\n");
        return;
    }
    if(X <= x0){
        printf("Error: X should > x0.\n");
        return;
    }
    if(!f || !x_out || !y_out){
        printf("Error: null pointer.\n");
        return;
    }
    
    double h = (X - x0) / N;
    double x = x0, y = y0;

    x_out[0] = x0; y_out[0] = y0;
    for(int i = 0; i < N; i++){
        double y_new = y + h * f(x, y);
        double x_next = x + h;
        y += h / 2.0 * (f(x, y) + f(x_next, y_new));
        x = x_next;
        x_out[i + 1] = x;
        y_out[i + 1] = y;
    }
}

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
void runge_kutta_sec_mid(odefunc f, double x0, double y0, double X, int N, double *x_out, double *y_out){
    if(N <= 0){
        printf("Error: N must > 0.\n");
        return;
    }
    if(X <= x0){
        printf("Error: X should > x0.\n");
        return;
    }
    if(!f || !x_out || !y_out){
        printf("Error: null pointer.\n");
        return;
    }
    
    double h = (X - x0) / N;
    double x = x0, y = y0;

    x_out[0] = x0; y_out[0] = y0;
    for(int i = 0; i < N; i++){
        double K1 = f(x, y);
        double K2 = f(x + h / 2.0, y + h / 2.0 * K1);
        y += K2 * h;
        x += h;
        x_out[i + 1] = x; 
        y_out[i + 1] = y;
    } 
}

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
void runge_kutta_sec_heun(odefunc f, double x0, double y0, double X, int N, double *x_out, double *y_out){
    if(N <= 0){
        printf("Error: N must > 0.\n");
        return;
    }
    if(X <= x0){
        printf("Error: X should > x0.\n");
        return;
    }
    if(!f || !x_out || !y_out){
        printf("Error: null pointer.\n");
        return;
    }
    
    double h = (X - x0) / N;
    double x = x0, y = y0;

    x_out[0] = x0; y_out[0] = y0;
    for(int i = 0; i < N; i++){
        double K1 = f(x, y);
        double K2 = f(x + h, y + h * K1);
        y += (K1 + K2) * h;
        x += h;
        x_out[i + 1] = x; 
        y_out[i + 1] = y;
    } 
}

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
void RK4(odefunc f, double x0, double y0, double X, int N, double *x_out, double *y_out){
    if(N <= 0){
        printf("Error: N must > 0.\n");
        return;
    }
    if(X <= x0){
        printf("Error: X should > x0.\n");
        return;
    }
    if(!f || !x_out || !y_out){
        printf("Error: null pointer.\n");
        return;
    }
    
    double h = (X - x0) / N;
    double x = x0, y = y0;

    x_out[0] = x0; y_out[0] = y0;
    for(int i = 0; i < N; i++){
        double K1 = f(x, y);
        double K2 = f(x + h / 2.0, y + h / 2.0 * K1);
        double K3 = f(x + h / 2.0, y + h / 2.0 * K2);
        double K4 = f(x + h, y + h * K3);
        y += (K1 + 2.0 * K2 + 2.0 * K3 + K4) * h / 6.0;
        x += h;
        x_out[i + 1] = x; 
        y_out[i + 1] = y;
    } 
}

// Single RK4 step
double rk4_step(odefunc f, double x, double y, double h) {
    double K1 = f(x, y);
    double K2 = f(x + h/2, y + h*K1/2);
    double K3 = f(x + h/2, y + h*K2/2);
    double K4 = f(x + h, y + h*K3);
    return y + h/6.0 * (K1 + 2*K2 + 2*K3 + K4);
}

/**
  * @brief Adams-Bashforth method
  * @param f Function to be solved, dy/dx (bivariate function)
  * @param x0 x-coordinate of the initial point
  * @param y0 y-coordinate of the initial point
  * @param X Upper bound of the solution domain
  * @param N Number of intervals
  * @param k Number of steps (2 to 4)
  * @param x_out Output array of x-coordinates
  * @param y_out Output array of y-coordinates
  */
void adams_bashforth(odefunc f, double x0, double y0, double X, int N, int k, double *x_out, double *y_out){
    if(k < 2 || k > 4){
        printf("Error: k should be in 2~4.\n");
        return;
    }
    if(N <= 0){
        printf("Error: N must > 0.\n");
        return;
    }
    if(N < k - 1){
        printf("Error: N is too small for k.\n");
        return;
    }
    if(X <= x0){
        printf("Error: X should > x0.\n");
        return;
    }
    if(!f || !x_out || !y_out){
        printf("Error: null pointer.\n");
        return;
    }
    
    double h = (X - x0) / N;
    double *x = (double*)malloc((size_t)(N + 1) * sizeof(double));
    double *y = (double*)malloc((size_t)(N + 1) * sizeof(double));
    double * f_val = (double*)malloc((size_t)(N + 1) * sizeof(double));
    if(!x || !y || !f_val){
        free(x);
        free(y);
        free(f_val);
        printf("Error: malloc failed.\n");
        return;
    }

    x[0] = x0; y[0] = y0; f_val[0] = f(x0, y0);
    for(int i = 1; i < k; i++){
        x[i] = x[i - 1] + h;
        y[i] = rk4_step(f, x[i - 1], y[i - 1], h);
        f_val[i] = f(x[i], y[i]);
    }

    if(k == 2){
        for(int i = 1; i < N; i++){
            x[i + 1] = x[i] + h;
            y[i + 1] = y[i] + h / 2.0 * (3.0 * f_val[i] - f_val[i - 1]);
            f_val[i + 1] = f(x[i + 1], y[i + 1]);
        }
    }
    else if(k == 3){
        for(int i = 2; i < N; i++){
            x[i + 1] = x[i] + h;
            y[i + 1] = y[i] + h / 12.0 * (23.0 * f_val[i] - 16.0 * f_val[i - 1] + 5.0 * f_val[i - 2]);
            f_val[i + 1] = f(x[i + 1], y[i + 1]);
        }
    }
    else if(k == 4){
        for(int i = 3; i < N; i++){
            x[i + 1] = x[i] + h;
            y[i + 1] = y[i] + h / 24.0 * (55.0 * f_val[i] - 59.0 * f_val[i - 1] + 37.0 * f_val[i - 2] - 9.0 * f_val[i - 3]);
            f_val[i + 1] = f(x[i + 1], y[i + 1]);
        }
    }

    for (int i = 0; i <= N; i++) {
        x_out[i] = x[i];
        y_out[i] = y[i];
    }

    free(x); free(y); free(f_val);
}

/**
  * @brief Adams-Moulton method
  * @param f Function to be solved, dy/dx (bivariate function)
  * @param x0 x-coordinate of the initial point
  * @param y0 y-coordinate of the initial point
  * @param X Upper bound of the solution domain
  * @param N Number of intervals
  * @param k Number of steps (2 to 4)
  * @param x_out Output array of x-coordinates
  * @param y_out Output array of y-coordinates
  */
void adams_moulton(odefunc f, double x0, double y0, double X, int N, int k, double *x_out, double *y_out){
    if(k < 2 || k > 4){
        printf("Error: k should be in 2~4.\n");
        return;
    }
    if(N <= 0){
        printf("Error: N must > 0.\n");
        return;
    }
    if (N < k - 1) {
        printf("Error: N is too small for k.\n");
        return;
    }
    if(X <= x0){
        printf("Error: X should > x0.\n");
        return;
    }
    if(!f || !x_out || !y_out){
        printf("Error: null pointer.\n");
        return;
    }

    double h = (X - x0) / N;
    double *x = (double*)malloc((size_t)(N + 1) * sizeof(double));
    double *y = (double*)malloc((size_t)(N + 1) * sizeof(double));
    double * f_val = (double*)malloc((size_t)(N + 1) * sizeof(double));
    if(!x || !y || !f_val){
        free(x);
        free(y);
        free(f_val);
        printf("Error: malloc failed.\n");
        return;
    }

    x[0] = x0; y[0] = y0; f_val[0] = f(x0, y0);
    for (int i = 1; i < k; i++) {
        x[i] = x0 + i * h;
        y[i] = rk4_step(f, x[i - 1], y[i - 1], h);
        f_val[i] = f(x[i], y[i]);
    }

    for (int i = k - 1; i < N; i++) {
        x[i + 1] = x0 + (i + 1) * h;
        double y_pred;
        if(k == 2) y_pred = y[i] + h / 2.0 * (3.0 * f_val[i] - f_val[i - 1]);
        else if(k == 3) y_pred = y[i] + h / 12.0 * (23.0 * f_val[i] - 16.0 * f_val[i - 1] + 5.0 * f_val[i - 2]);
        else if(k == 4) y_pred = y[i] + h / 24.0 * (55.0 * f_val[i] - 59.0 * f_val[i - 1] + 37.0 * f_val[i - 2] - 9.0 * f_val[i - 3]);
        double y_new = y_pred;

        for (int iter = 0; iter < 20; iter++) {
            double fy = f(x[i + 1], y_new);
            double y_next;
            if(k == 2) y_next = y[i] + h / 12.0 * (5.0 * fy + 8.0 * f_val[i] - f_val[i - 1]);
            else if(k == 3) y_next = y[i] + h / 24.0 * (9.0 * fy + 19.0 * f_val[i] - 5.0 * f_val[i - 1] + f_val[i - 2]);
            else if(k == 4) y_next = y[i] + h / 720.0 * (251.0 * fy + 646.0 * f_val[i] - 264.0 * f_val[i - 1] + 106.0 * f_val[i - 2] - 19.0 * f_val[i - 3]);
            
            double diff = fabs(y_next - y_new);
            y_new = y_next;
            if(diff < 1e-12) break;
        }

        y[i + 1] = y_new;
        f_val[i + 1] = f(x[i + 1], y[i + 1]);
    }

    for (int i = 0; i <= N; i++) { 
        x_out[i] = x[i]; y_out[i] = y[i];
    }

    free(x); free(y); free(f_val);
}

/**
  * @brief AB4-AM4 predictor-corrector method
  * @param f Function to be solved, dy/dx (bivariate function)
  * @param x0 x-coordinate of the initial point
  * @param y0 y-coordinate of the initial point
  * @param X Upper bound of the solution domain
  * @param N Number of intervals
  * @param x_out Output array of x-coordinates
  * @param y_out Output array of y-coordinates
  */
void pc_ab4_am4(odefunc f, double x0, double y0, double X, int N, double *x_out, double *y_out){
    if (N < 3) {
        printf("Error: N must be >= 3 for AB4-AM4.\n");
        return;
    }
    if(X <= x0){
        printf("Error: X should > x0.\n");
        return;
    }
    if(!f || !x_out || !y_out){
        printf("Error: null pointer.\n");
        return;
    }

    double h = (X - x0) / N;
    double *x = (double*)malloc((size_t)(N + 1) * sizeof(double));
    double *y = (double*)malloc((size_t)(N + 1) * sizeof(double));
    double * f_val = (double*)malloc((size_t)(N + 1) * sizeof(double));
    if(!x || !y || !f_val){
        free(x);
        free(y);
        free(f_val);
        printf("Error: malloc failed.\n");
        return;
    }

    x[0] = x0; y[0] = y0; f_val[0] = f(x0, y0);
    for (int i = 1; i <= 3; i++) {
        x[i] = x0 + i * h;
        y[i] = rk4_step(f, x[i - 1], y[i - 1], h);
        f_val[i] = f(x[i], y[i]);
    }

    for(int i = 3; i < N; i++){
        x[i + 1] = x0 + (i + 1) * h;
        double y_pred = y[i] + h / 24.0 * (55.0 * f_val[i] - 59.0 * f_val[i - 1] + 37.0 * f_val[i - 2] - 9.0 * f_val[i - 3]);
        double f_pred = f(x[i + 1], y_pred);
        y[i + 1] = y[i] + h / 24.0 * (9.0 * f_pred + 19.0 * f_val[i] - 5.0 * f_val[i - 1] + f_val[i - 2]);
        f_val[i + 1] = f(x[i + 1], y[i + 1]);
    }

    for(int i = 0; i <= N; i++){
        x_out[i] = x[i]; y_out[i] = y[i];
    }

    free(x); free(y); free(f_val);
}

/**
  * @brief Solve the IVP y'' = f(x,y,y'), y(a)=alpha, y'(a)=s using RK4 and return y(b)
  * @param f Function to be solved, y'' = f(x, y, y')
  * @param a Lower bound of the interval
  * @param b Upper bound of the interval
  * @param alpha Initial y-coordinate y(a)
  * @param s Initial slope y'(a)
  * @param h Step size   
  * @return Value of y(b) at the final point
  */
double solve_ivp(odefunc3 f, double a, double b, double alpha, double s, double h) {
    double x = a, y = alpha, v = s;
    while (x < b) {
        double k1_y = v;
        double k1_v = f(x, y, v);
        double k2_y = v + h / 2.0 * k1_v;
        double k2_v = f(x + h / 2.0, y + h / 2.0 * k1_y, v + h / 2.0 * k1_v);
        double k3_y = v + h / 2.0 * k2_v;
        double k3_v = f(x + h / 2.0, y + h / 2.0 * k2_y, v + h / 2.0 * k2_v);
        double k4_y = v + h * k3_v;
        double k4_v = f(x + h, y + h * k3_y, v + h * k3_v);
        
        y += h / 6.0 * (k1_y + 2.0 * k2_y + 2.0 * k3_y + k4_y);
        v += h / 6.0 * (k1_v + 2.0 * k2_v + 2.0 * k3_v + k4_v);
        x += h;
    }
    return y;
}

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
                     int N, double *x_out, double *y_out){
    if (N < 1) {
        printf("Error: N must be >= 1.\n");
        return;
    }
    if (b <= a) {
        printf("Error: b should > a.\n");
        return;
    }
    if (!f1 || !f2 || !x_out || !y_out) {
        printf("Error: null pointer.\n");
        return;
    }

    double h = (b - a) / N;

    // (1) Solve the IVP y1'' = p y1' + q y1 + r, y1(a) = alpha, y1'(a) = 0 to obtain y1(b)
    double y1_b = solve_ivp(f1, a, b, alpha, 0.0, h);

    // (2) Solve the IVP y2'' = p y2' + q y2, y2(a) = 0, y2'(a) = 1 to obtain y2(b)
    double y2_b = solve_ivp(f2, a, b, 0.0, 1.0, h);

    // (3) Compute s = (beta - y1(b)) / y2(b)
    if (fabs(y2_b) < 1e-12) {
        printf("Error: y2(b) is too close to zero.\n");
        return;
    }
    double s = (beta - y1_b) / y2_b;

    // (4) The solution of the original boundary value problem is y(x) = y1(x) + s * y2(x)
    // To output the complete grid data, directly solve the IVP with initial conditions y(a)=alpha, y'(a)=s using RK4,
    // This is mathematically equivalent to y1(x) + s * y2(x) and needs only one integration, which is more efficient.
    
    double *x = (double*)malloc((size_t)(N + 1) * sizeof(double));
    double *y = (double*)malloc((size_t)(N + 1) * sizeof(double));
    if(!x || !y){
        free(x);
        free(y);
        printf("Error: malloc failed.\n");
        return;
    }

    x[0] = a;
    y[0] = alpha;
    double v = s;

    for(int i = 0; i < N; i++){
        double k1_y = v;
        double k1_v = f1(x[i], y[i], v);
        double k2_y = v + h / 2.0 * k1_v;
        double k2_v = f1(x[i] + h / 2.0, y[i] + h / 2.0 * k1_y, v + h / 2.0 * k1_v);
        double k3_y = v + h / 2.0 * k2_v;
        double k3_v = f1(x[i] + h / 2.0, y[i] + h / 2.0 * k2_y, v + h / 2.0 * k2_v);
        double k4_y = v + h * k3_v;
        double k4_v = f1(x[i] + h, y[i] + h * k3_y, v + h * k3_v);

        x[i + 1] = a + (i + 1) * h;
        y[i + 1] = y[i] + h / 6.0 * (k1_y + 2.0 * k2_y + 2.0 * k3_y + k4_y);
        v += h / 6.0 * (k1_v + 2.0 * k2_v + 2.0 * k3_v + k4_v);
    }

    for(int i = 0; i <= N; i++){
        x_out[i] = x[i]; 
        y_out[i] = y[i];
    }

    free(x); 
    free(y);
}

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
                        double *x_out, double *y_out){
    if (N < 1 || b <= a || !f || !x_out || !y_out) {
        printf("Error: Invalid parameters in shooting_nonlinear.\n");
        return;
    }

    double h = (b - a) / N;
    
    // Define the target function F(t) = y(b; t) - beta
    double F0 = solve_ivp(f, a, b, alpha, t0, h) - beta;
    double F1 = solve_ivp(f, a, b, alpha, t1, h) - beta;
    double s = t1; // Final initial slope to be found
    int iter = 0;

    // Secant iteration to find t such that F(t) = 0
    while (fabs(F1) > tol && iter < max_iter) {
        if (fabs(F1 - F0) < 1e-12) {
            printf("Error: Division by zero in secant method.\n");
            return;
        }
        
        // Secant method update formula
        s = t1 - F1 * (t1 - t0) / (F1 - F0);
        
        // Update previous values
        t0 = t1;
        F0 = F1;
        t1 = s;
        F1 = solve_ivp(f, a, b, alpha, t1, h) - beta;
        iter++;
    }

    if (iter == max_iter) {
        printf("Warning: Nonlinear shooting method did not converge within %d iterations.\n", max_iter);
    }

    // Perform the final integration using the computed slope s and output the complete arrays
    double *x = (double*)malloc((size_t)(N + 1) * sizeof(double));
    double *y = (double*)malloc((size_t)(N + 1) * sizeof(double));
    if(!x || !y){
        free(x); free(y);
        printf("Error: malloc failed in shooting_nonlinear.\n");
        return;
    }

    x[0] = a; y[0] = alpha; double v = s;
    for(int i = 0; i < N; i++){
        double k1_y = v;
        double k1_v = f(x[i], y[i], v);
        double k2_y = v + h / 2.0 * k1_v;
        double k2_v = f(x[i] + h / 2.0, y[i] + h / 2.0 * k1_y, v + h / 2.0 * k1_v);
        double k3_y = v + h / 2.0 * k2_v;
        double k3_v = f(x[i] + h / 2.0, y[i] + h / 2.0 * k2_y, v + h / 2.0 * k2_v);
        double k4_y = v + h * k3_v;
        double k4_v = f(x[i] + h, y[i] + h * k3_y, v + h * k3_v);

        x[i + 1] = a + (i + 1) * h;
        y[i + 1] = y[i] + h / 6.0 * (k1_y + 2.0 * k2_y + 2.0 * k3_y + k4_y);
        v += h / 6.0 * (k1_v + 2.0 * k2_v + 2.0 * k3_v + k4_v);
    }

    for(int i = 0; i <= N; i++){
        x_out[i] = x[i]; y_out[i] = y[i];
    }

    free(x); free(y);
}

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
                   int N, double *x_out, double *y_out){
    if (N < 2) {
        printf("Error: N must be >= 2.\n");
        return;
    }
    if (b <= a) {
        printf("Error: b should > a.\n");
        return;
    }
    if (!p || !q || !r || !x_out || !y_out) {
        printf("Error: null pointer.\n");
        return;
    }

    // (1) Compute the step size h
    double h = (b - a) / N;
    
    // Number of internal unknowns M = N - 1 (corresponding to nodes x_1 to x_{N-1})
    int M = N - 1;

    // Allocate the tridiagonal matrix elements and the right-hand-side vector
    // Matrix A is an M x M tridiagonal matrix, stored as three 1D arrays
    double *diag  = (double*)malloc((size_t)M * sizeof(double)); // Main diagonal a_{i,i}
    double *lower = (double*)malloc((size_t)M * sizeof(double)); // Sub-diagonal a_{i,i-1} (lower[0] unused)
    double *upper = (double*)malloc((size_t)M * sizeof(double)); // Super-diagonal a_{i,i+1} (upper[M-1] unused)
    double *rhs   = (double*)malloc((size_t)M * sizeof(double)); // Right-hand-side vector b
    double *y     = (double*)malloc((size_t)M * sizeof(double)); // Vector y to be solved

    if(!diag || !lower || !upper || !rhs || !y){
        free(diag); free(lower); free(upper); free(rhs); free(y);
        printf("Error: malloc failed.\n");
        return;
    }

    // (1) Construct the tridiagonal matrix A and the right-hand-side vector b
    // 1) For i = 1, ..., N-1: (array index k = 0, ..., M-1 in C)
    for (int i = 1; i <= N - 1; i++) {
        int k = i - 1;
        double xi = a + i * h;
        double pi = p(xi);
        double qi = q(xi);
        double ri = r(xi);

        diag[k] = -(2.0 + h * h * qi);
        rhs[k]  = h * h * ri;

        // Row 0 has no sub-diagonal element
        if (k > 0) {
            lower[k] = 1.0 + h / 2.0 * pi;
        }
        // The last row has no super-diagonal element
        if (k < M - 1) {
            upper[k] = 1.0 - h / 2.0 * pi;
        }
    }

    // 2) Account for the boundary conditions
    // Case i = 1 (corresponding to array index 0)
    double x1 = a + h;
    rhs[0] -= (1.0 + h / 2.0 * p(x1)) * alpha;

    // Case i = N-1 (corresponding to array index M-1)
    double xNm1 = a + (N - 1) * h;
    rhs[M - 1] -= (1.0 - h / 2.0 * p(xNm1)) * beta;

    // (3) Solve the linear system Ay = b using the Thomas algorithm
    // 1. Elimination step
    for (int k = 1; k < M; k++) {
        if (fabs(diag[k - 1]) < 1e-12) {
            printf("Error: Division by zero in Thomas algorithm.\n");
            free(diag); free(lower); free(upper); free(rhs); free(y);
            return;
        }
        double m = lower[k] / diag[k - 1];
        diag[k] -= m * upper[k - 1];
        rhs[k]  -= m * rhs[k - 1];
    }

    // 2. Back substitution
    y[M - 1] = rhs[M - 1] / diag[M - 1];
    for (int k = M - 2; k >= 0; k--) {
        y[k] = (rhs[k] - upper[k] * y[k + 1]) / diag[k];
    }

    // (4) Output the node values (assemble the complete x and y arrays)
    x_out[0] = a;
    y_out[0] = alpha;
    for (int k = 0; k < M; k++) {
        x_out[k + 1] = a + (k + 1) * h;
        y_out[k + 1] = y[k];
    }
    x_out[N] = b;
    y_out[N] = beta;

    // Free dynamically allocated memory
    free(diag); 
    free(lower); 
    free(upper); 
    free(rhs); 
    free(y);
}