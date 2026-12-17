/**
 * This file name stands for Numerical Solution of Linear Systems
 * Used for solving nonlinear equations numerically
 */
#ifndef NSLS_H__
#define NSLS_H__

#include <stdio.h>
#include <math.h>
#include <stdlib.h>

// Define the order of the square matrix for Gaussian elimination here (modifiable)
#define N 3

 /**
  * @brief Compute the vector 1-norm
  * @param x Vector whose 1-norm is to be computed
  * @param n Vector dimension
  * @return Vector 1-norm
  */
double vector_norm_1(double *x, int n);

/**
  * @brief Compute the vector 2-norm
  * @param x Vector whose 2-norm is to be computed
  * @param n Vector dimension
  * @return Vector 2-norm
  */
double vector_norm_2(double *x, int n);

/**
  * @brief Compute the vector infinity norm
  * @param x Vector whose infinity norm is to be computed
  * @param n Vector dimension
  * @return Vector infinity norm
  */
double vector_norm_inf(double *x, int n);

/**
  * @brief Compute the matrix 1-norm
  * @param A Matrix whose 1-norm is to be computed
  * @param rows Number of matrix rows
  * @param cols Number of matrix columns
  * @return Matrix 1-norm
  */
double matrix_norm_1(double *A, int rows, int cols);

/**
  * @brief Compute the matrix infinity norm
  * @param A Matrix whose infinity norm is to be computed
  * @param n Vector dimension
  * @return Matrix infinity norm
  */
double matrix_norm_inf(double *A, int rows, int cols);

/**
  * @brief Solve the linear system using Gaussian elimination
  * @param A Left-hand-side coefficient matrix
  * @param b Right-hand-side result vector
  * @param x Solution vector
  * @param n Vector dimension
  * @return Correct or error status
  */
int gaussian_elimination(double **A, double *b, double *x, int n);

/**
  * @brief LU decomposition (Doolittle decomposition)
  * @details Matrices L and U are stored together in matrix A; the diagonal entries of L default to 1. The resulting vector piv gives, for each row, the column index of the 1 minus 1
  *			     The resulting matrix piv indicates, for each row, the column index of the 1 minus 1
  * @param A Matrix of length n*n (stored in row-major order)
  * @param n Matrix dimension
  * @param piv Permutation vector of length n storing row permutation information; the result gives the position of the 1 in each row
  * @return Correct or error status
  */
int doolittle_decomposition(double *A, int n, int *piv);

/**
  * @brief Solve the linear system AX = b using LU factors
  * @param A Matrix of length n*n (stored in row-major order)
  * @param n Matrix dimension
  * @param piv Permutation vector of length n storing row permutation information; the result gives the position of the 1 in each row
  * @param b Right-hand-side vector
  * @param x Solution vector
  * @return Result or failure status
  */
int doolittle_solve(double* A, int n, int* piv, double *b, double *x);

/**
  * @brief Solve the linear system AX = b using Gaussian elimination with partial pivoting (column pivoting)
  * @param A Matrix of length N*N (stored in row-major order)
  * @param b Right-hand-side vector
  * @param x Result vector
  * @param n Matrix dimension
  * @return Correct or error status
  */
int column_pivoting_gaussian_elimination(double **A, double *b, double *x, int n);

/**
  * @brief Solve the linear system AX = b using Gaussian elimination with complete pivoting
  * @param A[N][N] Matrix of length N*N (stored in row-major order)
  * @param b[N] Right-hand-side vector
  * @param x[N] Result vector
  * @param n Matrix dimension
  * @return Correct or error status
  */
int complete_pivoting_gaussian_elimination(double A[N][N], double b[N], double x[N], int n);

/**
  * @brief Cholesky decomposition
  * @param A Matrix of length n*n (stored in row-major order)
  * @param L Lower triangular matrix obtained from the decomposition
  * @param n Matrix dimension
  * @return Correct or error status
  */
int cholesky(double* A, double* L, int n);

/**
  * @brief Solve the linear system Ax = b using Cholesky decomposition
  * @param L Lower triangular matrix obtained from the decomposition
  * @param b Right-hand-side vector
  * @param x Matrix solution vector
  * @param n Matrix dimension
  */
int cholesky_solve(double* L, double* b, double* x, int n);

/**
  * @brief Solve the linear system using the Thomas algorithm
  * @param *a Sub-diagonal (length n, a[0] unused)
  * @param *b Main diagonal (length n)
  * @param *c Super-diagonal (length n, c[n-1] unused)
  * @param *d Right-hand-side vector
  * @param *x Matrix solution vector
  * @param n Matrix dimension
  * @return Correct or error status
  */
int thomas_algorithm(double* a, double* b, double* c, double* d, double* x, int n);

/**
  * @brief Solve the linear system using banded Gaussian elimination
  * @param A Coefficient matrix (stored densely, but loops are limited to the band)
  * @param b Right-hand-side vector
  * @param x Matrix solution vector
  * @param n Matrix dimension
  * @param p Upper bandwidth
  * @param q Lower bandwidth
  * @return Correct or error status
  */
int banded_gaussian_elimination(double** A, double* b, double* x, int n, int p, int q);

/**
  * @brief Solve the linear system using the Jacobi iterative method
  * @param *A Coefficient matrix
  * @param *b Right-hand-side vector
  * @param *x Matrix solution vector
  * @param n Matrix dimension
  * @param tol Iteration tolerance
  * @param maxit Maximum number of iterations
  * @return Number of iterations or failure status
  */
int jacobi_iteration_method(double* A, double* b, double* x, int n, double tol, int maxit);

/**
  * @brief Solve the linear system using the Gauss Seidel iterative method
  * @param *A Coefficient matrix
  * @param *b Right-hand-side vector
  * @param *x Matrix solution vector
  * @param n Matrix dimension
  * @param tol Iteration tolerance
  * @param maxit Maximum number of iterations
  * @return Number of iterations or failure status
  */
int gauss_seidel_iteration_method(double* A, double* b, double* x, int n, double tol, int maxit);

/**
  * @brief Solve the linear system using the successive over-relaxation (SOR) iterative method
  * @param *A Coefficient matrix
  * @param *b Right-hand-side vector
  * @param *x Matrix solution vector
  * @param n Matrix dimension
  * @param omiga Relaxation factor
  * @param tol Iteration tolerance
  * @param maxit Maximum number of iterations
  * @return Number of iterations or failure status
  */
int SOR_method(double* A, double* b, double* x, int n, double omiga, double tol, int maxit);

#endif
