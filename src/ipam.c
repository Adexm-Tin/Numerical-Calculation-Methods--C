#include "ipam.h"
#include "nsls.h"

/**
  * @brief Compute the Lagrange interpolation at the target point
  * @param *x Array of x-coordinates of known points (node x-coordinates)
  * @param *y Array of y-coordinates of known points (node y-coordinates)
  * @param n Number of nodes (including endpoints)
  * @param x_target x-coordinate of the target point
  * @return Lagrange interpolation at the target point
  */
double lagrange_interpolation(const double *x, const double *y, int n, double x_target){
    // Check whether the pointer is null
    if (!x || !y) {
        printf("Error: null pointer.\n");
        return NAN;
    }

    // Check whether n is 0 or less than 0
    if (n <= 0) {
        printf("Error: n <= 0.\n");
        return NAN;
    }

    // Check whether n is 1
    if (n == 1) {
        return y[0];
    }

    // Check whether the nodes are duplicated
    for (int i = 0; i < n; i++) {
        for(int j = i + 1; j < n; j++){
            if(x[i] == x[j]){
                printf("Error: non-distinct nodes.\n");
                return NAN;
            }
        }
    }

    for (int i = 0; i < n; i++) {
        if (x_target == x[i]) {
            return y[i];
        }
    }

    double Lag = 0.0;

    for(int i = 0; i < n; i++){
        double tmp = y[i];
        for(int j = 0; j < n; j++){
            if(j != i)
            tmp *= (x_target - x[j]) / (x[i] - x[j]);
        }
        Lag += tmp;
    }

    return Lag;
}

/**
  * @brief Compute the divided-difference table for Newton interpolation
  * @param *x Array of x-coordinates of known points (node x-coordinates)
  *           Should be a strictly increasing array
  * @param *y Array of y-coordinates of known points (node y-coordinates)
  * @param **coff Divided-difference table
  * @param n Number of nodes
  * @return 1 on success, 0 otherwise
  */
int newton_coff(const double *x, const double *y, double **coff, int n){
    // Check whether the pointer is null
    if (!x || !y || !coff) {
        printf("Error: null pointer.\n");
        return 0;
    }
    // Check whether the value of n is greater than 0
    if (n <= 0) {
        printf("Error: n <= 0.\n");
        return 0;
    }

    for (int i = 0; i < n; i++) {
        if (!coff[i]) {
            printf("Error: null pointer.\n");
            return 0;
        }
    }
    
    // Check whether the nodes are distinct
    for (int i = 0; i < n; i++) {
        for (int j = i + 1; j < n; j++) {
            if (x[i] == x[j]) {
                printf("Error: non-distinct nodes.\n");
                return 0;
            }
        }
    }

    for(int i = 0; i < n; i++){
        coff[i][0] = y[i];
    }

    // The main diagonal elements are the Newton interpolation coefficients
    for(int i = 1; i < n; i++){
        for(int j = 1; j <= i; j++){
            coff[i][j] = (coff[i][j - 1] - coff[i - 1][j - 1])
                         / (x[i] - x[i - j]);
        }
    }

    return 1;
}

/**
  * @brief Compute the Newton interpolation at the target point
  * @param *x Array of x-coordinates of known points (node x-coordinates)
  *           Should be a strictly increasing array
  * @param **coff Divided-difference table
  * @param n Number of nodes
  * @param x_target x-coordinate of the target point
  * @return Newton interpolation at the target point
  */
double newton_interpolation(const double *x, double **coff, int n, double x_target){
    // Check whether the pointer is null
    if (!x || !coff) {
        printf("Error: null pointer.\n");
        return NAN;
    }
    // Check whether n is greater than 0
    if (n <= 0) {
        printf("Error: n <= 0.\n");
        return NAN;
    }
    // Check whether the pointer is null
    if (!coff[0]) {
        printf("Error: null pointer.\n");
        return NAN;
    }
    for (int i = 1; i < n; i++) {
        if (!coff[i]) {
            printf("Error: null pointer.\n");
            return NAN;
        }
    }
    
    double Ni = coff[0][0];
    double multi = 1.0;

    for(int i = 1; i < n; i++){
        multi *= (x_target - x[i - 1]);
        Ni += coff[i][i] * multi;
    }
    return Ni;
}

/**
  * @brief Compute the piecewise linear interpolation at the target point
  * @param *x Array of x-coordinates of known points (node x-coordinates)
  *           Should be a strictly increasing array
  * @param *y Array of y-coordinates of known points (node y-coordinates)
  * @param n Number of nodes (n must be greater than or equal to 2)
  * @param x_target x-coordinate of the target point
  * @return Piecewise linear interpolation at the target point
  */
double piecelin_interpolation(const double *x, const double *y, int n, double x_target){
    // Check whether the pointer is null
    if (!x || !y) {
        printf("Error: null pointer.\n");
        return NAN;
    }
    // Check whether the value of n is greater than or equal to 2
    if (n < 2) {
        printf("Error: n < 2.\n");
        return NAN;
    }
    // Check whether the target x-coordinate is NAN
    if (isnan(x_target)) {
        return NAN;
    }
    // Check whether the input array is strictly increasing
    for (int i = 0; i < n - 1; i++) {
        if (!(x[i] < x[i + 1])) {
            printf("Error: x must be strictly increasing.\n");
            return NAN;
        }
    }
    
    if(x_target < x[0] || x_target > x[n - 1]){
        printf("Error: x_target out of range.\n");
        return NAN;
    }

    for (int i = 0; i < n - 1; i++) {
        if (x_target < x[i] || x_target > x[i + 1]) {
            continue;
        }
        if (x_target == x[i]) {
            return y[i];
        }
        if (x_target == x[i + 1]) {
            return y[i + 1];
        }
        double k = (y[i + 1] - y[i]) / (x[i + 1] - x[i]);
        return y[i] + k * (x_target - x[i]);
    }

    return NAN;
}

/**
  * @brief Compute the Hermite basis functions
  * @param t Input independent variable
  * @return Basis function value at the given independent variable
  */
static double h_00(double t){
    return (1.0 + 2.0 * t) * (1.0 - t) * (1.0 - t);
}

static double h_10(double t){
    return t * t * (3.0 - 2.0 * t);
}

static double h_01(double t){
    return t * (1.0 - t) * (1.0 - t);
}

static double h_11(double t){
    return -t * t * (1.0 - t);
}

/**
  * @brief Compute the piecewise cubic Hermite interpolation at the target point
  * @param *x Array of x-coordinates of known points (node x-coordinates), must be strictly increasing
  * @param *y Array of y-coordinates of known points (node y-coordinates)
  * @param *m Array of derivative values at known points (node derivative values)
  * @param n Number of nodes
  * @param x_target x-coordinate of the target point
  * @return Piecewise cubic Hermite interpolation at the target point, or NAN on error
  */
double hermite_interpolation(const double *x, const double *y, const double *m, 
                                int n, double x_target){
    // Check whether the pointer is null
    if (!x || !y || !m) {
        printf("Error: null pointer.\n");
        return NAN;
    }
    // Check whether n is greater than or equal to 2
    if (n < 2) {
        printf("Error: n < 2.\n");
        return NAN;
    }
    // Check whether the input target point is NAN
    if (isnan(x_target)) {
        return NAN;
    }
    // Check whether the input array is strictly increasing
    for (int i = 0; i < n - 1; i++) {
        if (!(x[i] < x[i + 1])) {
            printf("Error: x must be strictly increasing.\n");
            return NAN;
        }
    }
    // Check whether the target point is out of range
    if(x_target < x[0] || x_target > x[n - 1]){
        printf("Error: x_target out of range.\n");
        return NAN;
    }

    for (int i = 0; i < n - 1; i++) {
        if (x_target < x[i] || x_target > x[i + 1]) {
            continue;
        }

        if (x_target == x[i]) {
            return y[i];
        }

        if (x_target == x[i + 1]) {
            return y[i + 1];
        }

        double hi = x[i + 1] - x[i];
        double t = (x_target - x[i]) / hi;

        return y[i] * h_00(t)
             + y[i + 1] * h_10(t)
             + hi * m[i] * h_01(t)
             + hi * m[i + 1] * h_11(t);
    }

    return NAN;
}

/**
  * @brief Compute the cubic spline interpolation at the target point (natural boundary conditions)
  * @param *x Array of x-coordinates of known points (node x-coordinates)
  * @param *y Array of y-coordinates of known points (node y-coordinates)
  * @param n Number of nodes
  * @param x_target x-coordinate of the target point
  * @return Cubic spline interpolation at the target point, or NAN on failure
  */
double cubic_spline_interp_natural(const double *x, const double *y, int n, double x_target){
    // Check whether the pointer is null
    if (!x || !y) {
        printf("Error: null pointer.\n");
        return NAN;
    }
    // Check whether n is less than 3
    if (n < 3) {
        printf("Error: n < 3.\n");
        return NAN;
    }
    // Check whether the node array is strictly increasing
    for (int i = 0; i < n - 1; i++) {
        if (!(x[i] < x[i + 1])) {
            printf("Error: x must be strictly increasing.\n");
            return NAN;
        }
    }
    // Check whether the target point is NAN
    if (isnan(x_target)) {
        return NAN;
    }
    // Check whether the target point is out of range
    if(x_target < x[0] || x_target > x[n - 1]){
        printf("Error: x_target out of range.\n");
        return NAN;
    }

    /* Allocate all work arrays at once: h(n-1) + lamda(n-2) + miu(n-2) + d(n-2)
       + mid(n-2) + Mnew(n), 6n-9 doubles in total */
    size_t total = (size_t)(n - 1) + 4 * (size_t)(n - 2) + (size_t)n;
    double *buf = (double *)calloc(total, sizeof(double));
    if (!buf) {
        printf("Error: memory allocation failed.\n");
        return NAN;
    }

    double *h     = buf;
    double *lamda = h     + (n - 1);
    double *miu   = lamda + (n - 2);
    double *d     = miu   + (n - 2);
    double *mid   = d     + (n - 2);
    double *Mnew  = mid   + (n - 2);

    for(int i = 0; i < n - 1; i++){
        h[i] = x[i + 1] - x[i];
    }

    // Super-diagonal vector
    for(int i = 0; i < (n - 3); i++){
        lamda[i] = h[i + 1] / (h[i] + h[i + 1]);
    }

    // Sub-diagonal vector
    miu[0] = 0.0;  // Not used
    for (int i = 1; i < n - 2; i++) {
        miu[i] = h[i] / (h[i] + h[i + 1]);
    }

    // Right-hand-side vector
    for(int i = 0; i < (n - 2); i++){
        d[i] = 6.0 / (h[i] + h[i + 1]) * 
            ((y[i + 2] - y[i + 1]) / h[i + 1] - (y[i + 1] - y[i]) / h[i]);
    }

    // Main-diagonal vector
    for(int i = 0; i < n - 2; i++){
        mid[i] = 2.0;
    }

    Mnew[0] = 0.0;
    Mnew[n - 1] = 0.0;

    // Solve for the coefficient vector using the Thomas algorithm
    if(!thomas_algorithm(miu, mid, lamda, d, &Mnew[1], n - 2)){
        printf("Error: Thomas algorithm failed.\n");
        free(buf);
        return NAN;
    }

    for (int i = 0; i < n; i++) {
        if (x_target == x[i]) {
            free(buf);
            return y[i];
        }
    }
    
    double S = NAN;
    for(int i = 0; i < n - 1; i++){
        if((x_target > x[i]) && (x_target < x[i + 1])){
            double p1 = Mnew[i] * (x[i + 1] - x_target) * 
                (x[i + 1] - x_target) * (x[i + 1] - x_target) / 6.0 / h[i];
            double p2 = Mnew[i + 1] * (x_target - x[i]) * (x_target - x[i]) * 
                (x_target - x[i]) / 6.0 / h[i];
            double p3 = (y[i] - Mnew[i] * h[i] * h[i] / 6.0) * 
                (x[i + 1] - x_target) / h[i];
            double p4 = (y[i + 1] - Mnew[i + 1] * h[i] * h[i] / 6.0) * 
                (x_target - x[i]) / h[i];
            S = p1 + p2 + p3 + p4;
            break;
        }
    }
    
    free(buf);
    return S;
}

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
                                  int n, double x_target){
    // Check whether the pointer is null
    if (!x || !y) {
        printf("Error: null pointer.\n");
        return NAN;
    }
    // Check whether n is less than 3
    if (n < 3) {
        printf("Error: n < 3.\n");
        return NAN;
    }
    // Check whether the node array is strictly increasing
    for (int i = 0; i < n - 1; i++) {
        if (!(x[i] < x[i + 1])) {
            printf("Error: x must be strictly increasing.\n");
            return NAN;
        }
    }
    // Check whether the target point is NAN
    if (isnan(x_target)) {
        return NAN;
    }
    // Check whether the target point is out of range
    if(x_target < x[0] || x_target > x[n - 1]){
        printf("Error: x_target out of range.\n");
        return NAN;
    }

    /* h(n-1) + lamda(n) + miu(n) + d(n) + mid(n) + M(n) = 6n - 1 doubles */
    size_t total = (size_t)(n - 1) + 5 * (size_t)n;
    double *buf = (double *)calloc(total, sizeof(double));
    if (!buf) {
        printf("Error: memory allocation failed.\n");
        return NAN;
    }

    double *h     = buf;
    double *lamda = h     + (n - 1);
    double *miu   = lamda + n;
    double *d     = miu   + n;
    double *mid   = d     + n;
    double *M     = mid   + n;

    for(int i = 0; i < n - 1; i++){
        h[i] = x[i + 1] - x[i];
    }

    // Super-diagonal vector
    lamda[0] = 1.0;
    lamda[n - 1] = 0.0;
    for(int i = 1; i < (n - 1); i++){
        lamda[i] = h[i] / (h[i - 1] + h[i]);
    }

    // Sub-diagonal vector
    miu[0] = 0.0;  // Not used
    miu[n - 1] = 1.0;
    for (int i = 1; i < n - 1; i++) {
        miu[i] = h[i - 1] / (h[i - 1] + h[i]);
    }

    // Right-hand-side vector
    for(int i = 1; i < (n - 1); i++){
        d[i] = 6.0 / (h[i - 1] + h[i]) * 
            ((y[i + 1] - y[i]) / h[i] - (y[i] - y[i - 1]) / h[i - 1]);
    }
    d[0] = 6.0 / h[0] * ((y[1] - y[0]) / h[0] - m0);
    d[n - 1] = 6.0 / h[n - 2] * (mn - (y[n - 1] - y[n - 2]) / h[n - 2]);

    // Main-diagonal vector
    for(int i = 0; i < n; i++){
        mid[i] = 2.0;
    }

    for (int i = 0; i < n; i++) {
        if (x_target == x[i]) {
            free(buf);
            return y[i];
        }
    }

    // Solve for the coefficient vector using the Thomas algorithm
    if(!thomas_algorithm(miu, mid, lamda, d, M, n)){
        printf("Error: Thomas algorithm failed.\n");
        free(buf);
        return NAN;
    }

    double S = NAN;
    for(int i = 0; i < n - 1; i++){
        if((x_target > x[i]) && (x_target < x[i + 1])){
            double p1 = M[i] * (x[i + 1] - x_target) * 
                (x[i + 1] - x_target) * (x[i + 1] - x_target) / 6.0 / h[i];
            double p2 = M[i + 1] * (x_target - x[i]) * (x_target - x[i]) * 
                (x_target - x[i]) / 6.0 / h[i];
            double p3 = (y[i] - M[i] * h[i] * h[i] / 6.0) * 
                (x[i + 1] - x_target) / h[i];
            double p4 = (y[i + 1] - M[i + 1] * h[i] * h[i] / 6.0) * 
                (x_target - x[i]) / h[i];
            S = p1 + p2 + p3 + p4;
            break;
        }
    }
    
    free(buf);
    return S;
}

/**
  * @brief Compute n Chebyshev nodes on the interval [a, b]
  * @param *x Array of x-coordinates of known points
  * @param a Left endpoint of the interval (should be less than b)
  * @param b Right endpoint of the interval
  * @param n Number of nodes (should be greater than or equal to 1)
  */
void chebyshev_nodes(double *x, double a, double b, int n){
    // Check whether the pointer is null
    if (!x) {
        printf("Error: null pointer.\n");
        return;
    }
    // Check whether n is greater than 0
    if (n <= 0) {
        printf("Error: n <= 0.\n");
        return;
    }
    // Check whether the endpoints are NAN or infinite
    if (isnan(a) || isnan(b) || isinf(a) || isinf(b)) {
        printf("Error: a or b is not finite.\n");
        return;
    }
    // Check whether the interval is valid
    if (!(a < b)) {
        printf("Error: a must be less than b.\n");
        return;
    }
    
    for(int i = 0; i < n; i++){
        double theta = (2.0 * i + 1.0) * M_PI / 2.0 / n;
        x[n - 1 - i] = (a + b) / 2.0 + (b - a) / 2.0 * cos(theta);
    }
}

/**
  * @brief Compute the numerator and denominator polynomials of the Pade approximant
  * @param *c Taylor coefficients of f(x) at x=0, length m+n+1
  * @param m Order of the numerator polynomial
  * @param n Order of the denominator polynomial
  * @param *p Output, numerator polynomial coefficient array of length m+1 (coefficients of x^k)
  * @param *q Output, denominator polynomial coefficient array of length n+1 (coefficients of x^j)
  * @return 1 on success, 0 on failure
  */
int pade_approximation(const double *c, int m, int n, double *p, double *q){
    // Check whether the pointer is null
    if (!c || !p || !q) {
        printf("Error: null pointer.\n");
        return 0;
    }
    // Check whether the orders are non-negative
    if (m < 0 || n < 0) {
        printf("Error: m or n must be >= 0.\n");
        return 0;
    }

    // Initialize vector q
    q[0] = 1.0;
    for (int i = 1; i <= n; i++) {
        q[i] = 0.0;
    }

    // If n > 0, construct matrix C and vector d and solve
    if (n > 0) {
        // Allocate matrix A (n x n) and vectors b, q_vec (length n)
        double **A = (double **)malloc((size_t)n * sizeof(double *));
        double *b = (double *)malloc((size_t)n * sizeof(double));
        double *q_vec = (double *)malloc((size_t)n * sizeof(double));
        
        if (!A || !b || !q_vec) {
            printf("Error: memory allocation failed.\n");
            if (A) free(A);
            if (b) free(b);
            if (q_vec) free(q_vec);
            return 0;
        }

        for (int i = 0; i < n; i++) {
            A[i] = (double *)calloc((size_t)n, sizeof(double)); // Initialize to 0
            if (!A[i]) {
                printf("Error: memory allocation failed.\n");
                for (int k = 0; k < i; k++) free(A[k]);
                free(A); free(b); free(q_vec);
                return 0;
            }
        }
        // Construct the n x n matrix C and the right-hand-side vector d
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                int k = m + i - j; 
                if (k >= 0 && k <= m + n) {
                    A[i][j] = c[k];
                }
            }

            b[i] = -c[m + i + 1];
        }

        // Solve the linear system C * q_vec = d
        if (!column_pivoting_gaussian_elimination(A, b, q_vec, n)) {
            printf("Error: failed to solve the Pade linear system.\n");
            for (int i = 0; i < n; i++) free(A[i]);
            free(A);
            free(b);
            free(q_vec);
            return 0;
        }
        // Store the solution into vector q
        for (int i = 0; i < n; i++) {
            q[i + 1] = q_vec[i];
        }

        // Free temporary memory
        for (int i = 0; i < n; i++) free(A[i]);
        free(A);
        free(b);
        free(q_vec);
    }

    // Compute the numerator polynomial coefficients p
    for (int k = 0; k <= m; k++) {
        p[k] = 0.0;
        int max_j = (k < n) ? k : n;
        for (int j = 0; j <= max_j; j++) {
            p[k] += q[j] * c[k - j];
        }
    }

    return 1;
}

/**
  * @brief Evaluate the Pade approximant at the target point
  * @param m Order of the numerator polynomial
  * @param n Order of the denominator polynomial
  * @param *p Output, numerator polynomial coefficient array of length m+1 (coefficients of x^k)
  * @param *q Output, denominator polynomial coefficient array of length n+1 (coefficients of x^j)
  * @param x_target x-coordinate of the target point
  * @return Pade approximant value at the target point
  */
double pade_value(int m, int n, double *p, double *q, double x_target){
    if(!p || !q){
        printf("Error: null pointer.\n");
        return NAN;
    }

    double sum_nume = 0.0;     // Sum of the numerator polynomial
    double sum_deno = 0.0;      // Sum of the denominator polynomial

    for(int i = 0; i <= m; i++){
        sum_nume = sum_nume + p[i] * pow(x_target, i);
    }
    for(int j = 0; j <= n; j++){
        sum_deno = sum_deno + q[j] * pow(x_target, j);
    }

    return sum_nume / sum_deno;
}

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
 double bilinear_interpolation(const double *x, const double *y, const double *f, double x_tar, double y_tar, int n){
    // Check whether the pointer is null
    if (!x || !y || !f){
        printf("Error: null pointer.\n");
        return NAN;
    }
    // Check whether the number of nodes is greater than or equal to 2
    if (n < 2) {
        printf("Error: n must be >= 2.\n");
        return NAN;
    }
    // Check whether the node array is strictly increasing
    for (int i = 0; i < n - 1; i++) {
        if (!(x[i] < x[i + 1])) {
            printf("Error: x must be strictly increasing.\n");
            return NAN;
        }
    }
    for (int i = 0; i < n - 1; i++) {
        if (!(y[i] < y[i + 1])) {
            printf("Error: y must be strictly increasing.\n");
            return NAN;
        }
    }
    // Check whether the target point is out of range
    if (x_tar < x[0] || x_tar > x[n - 1] || y_tar < y[0] || y_tar > y[n - 1]) {
        printf("Error: target point out of range.\n");
        return NAN;
    }

    int x0 = 0;
    int y0 = 0;

    for(int i = 0; i < n - 1; i++){
        if(x_tar >= x[i] && x_tar <= x[i + 1]){
            x0 = i;
            break;
        }
    }
    for(int j = 0; j < n - 1; j++){
        if(y_tar >= y[j] && y_tar <= y[j + 1]){
            y0 = j;
            break;
        }       
    }

    double t = (x_tar - x[x0]) / (x[x0 + 1] - x[x0]);
    double u = (y_tar - y[y0]) / (y[y0 + 1] - y[y0]);

    double f0 = (1.0 - t) * (1.0 - u) * f[x0 + y0 * n] + 
                t * (1.0 - u) * f[x0 + 1 + y0 * n] +
                u * (1.0 - t) * f[x0 + (y0 + 1) * n] + 
                t * u * f[x0 + 1 + (y0 + 1) * n];
    
    return f0;
 }
