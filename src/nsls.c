#include "nsls.h"

/**
  * @brief Compute the vector 1-norm
  * @param x Vector whose 1-norm is to be computed
  * @param n Vector dimension
  * @return Vector 1-norm
  */
double vector_norm_1(double *x, int n) {
	double sum = 0.0;

	for (int i = 0; i < n; i++) {
		sum += fabs(x[i]);
	}

	return sum;
}

/**
  * @brief Compute the vector 2-norm
  * @param x Vector whose 2-norm is to be computed
  * @param n Vector dimension
  * @return Vector 2-norm
  */
double vector_norm_2(double *x, int n) {
	double sum = 0.0;

	for (int i = 0; i < n; i++) {
		sum += pow(x[i], 2);
	}

	return sqrt(sum);
}

/**
  * @brief Compute the vector infinity norm
  * @param x Vector whose infinity norm is to be computed
  * @param n Vector dimension
  * @return Vector infinity norm
  */
double vector_norm_inf(double *x, int n) {
	double max = 0.0;

	for (int i = 0; i < n; i++) {
		if (max < fabs(x[i]))
			max = fabs(x[i]);
	}

	return max;
}

/**
  * @brief Compute the matrix 1-norm
  * @param A Matrix whose 1-norm is to be computed
  * @param rows Number of matrix rows
  * @param cols Number of matrix columns
  * @return Matrix 1-norm
  */
double matrix_norm_1(double *A, int rows, int cols) {
	double sum_col = 0.0;
	double max_col = 0.0;

	for (int j = 0; j < cols; j++) {
		for (int i = 0; i < rows; i++) {
			sum_col += fabs(A[j + i * cols]);
		}
		if (sum_col > max_col)
			max_col = sum_col;
		sum_col = 0.0;
	}

	return max_col;
}

/**
  * @brief Compute the matrix infinity norm
  * @param A Matrix whose infinity norm is to be computed
  * @param n Vector dimension
  * @return Matrix infinity norm
  */
double matrix_norm_inf(double *A, int rows, int cols) {
	double sum_row = 0.0;
	double max_row = 0.0;

	for (int i = 0; i < rows; i++) {
		for (int j = 0; j < cols; j++) {
			sum_row += fabs(A[j + i * cols]);
		}
		if (sum_row > max_row)
			max_row = sum_row;
		sum_row = 0.0;
	}

	return max_row;
}

/**
  * @brief Solve the linear system using Gaussian elimination
  * @param A Left-hand-side coefficient matrix
  * @param b Right-hand-side result vector
  * @param x Solution vector
  * @param n Vector dimension
  * @return Correct or error status
  */
int gaussian_elimination(double **A, double *b, double *x, int n) {
	int i, j, k;
	double factor;

	// Check whether the pointer is null
    if (!A || !b || !x) {
        printf("Error: null pointer.\n");
        return 0;
    }
	// Check whether the dimensions match
	if (n <= 0) {
		printf("Error: dimension mismatch.\n");
		return 0;
	}

	// Elimination step
	for (k = 0; k < n - 1; k++) {
		// Check whether a zero pivot is produced during elimination
		if (fabs(A[k][k]) < 1e-14) {
			printf("Error: A zero pivot is encountered.\n");
			return 0;
		}
		for (i = k + 1; i < n; i++) {
			factor = A[i][k] / A[k][k];
			for (j = k + 1; j < n; j++) {
				A[i][j] -= factor * A[k][j];
			}
			b[i] -= factor * b[k];
			A[i][k] = 0.0;
		}
	}
	// Check whether the last pivot after elimination is 0
	if (fabs(A[n - 1][n - 1]) < 1e-14) {
		printf("Error: The last pivot equals zero.\n");
		return 0;
	}

	// Back substitution
	for (i = n - 1; i >= 0; i--) {
		double sum = 0.0;
		for (j = i + 1; j < n; j++) {
			sum += A[i][j] * x[j];
		}
		// Check whether a zero pivot is produced during back substitution
		if (fabs(A[i][i]) < 1e-14) {
			printf("Error: A zero pivot occurs during back substitution.\n");
			return 0;
		}

		x[i] = (b[i] - sum) / A[i][i];
	}

	return 1;
}

/**
  * @brief LU decomposition (Doolittle decomposition)
  * @details Matrices L and U are stored together in matrix A; the diagonal entries of L default to 1. The resulting vector piv gives, for each row, the column index of the 1 minus 1
  *			 The resulting matrix piv indicates, for each row, the column index of the 1 minus 1
  * @param A Matrix of length n*n (stored in row-major order)
  * @param n Matrix dimension
  * @param piv Permutation vector of length n storing row permutation information; the result gives the position of the 1 in each row
  * @return Correct or error status
  */
int doolittle_decomposition(double *A, int n, int *piv) {
	if (n <= 0) {
		printf("Error: invalid n.\n");
		return 0;
	}
	
	// Check whether the input pointers are null
	if (!A || !piv) {
		printf("Error: null pointer.\n");
		return 0;
	}
	
	for (int i = 0; i < n; i++) {
		piv[i] = i;
	}
	// Select the column pivot
	for (int k = 0; k < n - 1; k++) {
		int max_row = k;
		double max_val = fabs(A[k + k * n]);
		for (int i = k + 1; i < n; i++) {
			double val = fabs(A[k + i * n]);
			if (val > max_val) {
				max_row = i;
				max_val = val;
			}
		}
		if (max_val < 1e-14) {
			printf("Error: A zero pivot is encountered.\n");
			return 0;
		}
		// Swap rows
		if (max_row != k) {
			for (int j = 0; j < n; j++) {
				double tmp = A[k * n + j];
				A[k * n + j] = A[max_row * n + j];
				A[max_row * n + j] = tmp;
			}
			// Keep swap information
			int tmp = piv[k];
			piv[k] = piv[max_row];
			piv[max_row] = tmp;
		}
		// Elimination step
		for (int i = k + 1; i < n; i++) {
			double factor = A[i * n + k] / A[k * n + k];
			A[i * n + k] = factor;	// Save the lower triangular matrix L in matrix A[n][n]
			// Compute the upper triangular matrix U
			for (int j = k + 1; j < n; j++) {
				A[i * n + j] -= factor * A[k * n + j];
			}
		}
	}
	return 1;
}

/**
  * @brief Solve the linear system AX = b using LU decomposition
  * @param A Matrix of length n*n (stored in row-major order)
  * @param n Matrix dimension
  * @param piv Permutation vector of length n storing row permutation information; the result gives the position of the 1 in each row
  * @param b Result vector
  * @param x Solution vector
  * @return Result or failure status
  */
int doolittle_solve(double* A, int n, int* piv, double* b, double* x) {
	if (n <= 0) {
		printf("Error: invalid n.\n");
		return 0;
	}
	
	// Check whether the input pointers are null
	if (!A || !piv || !b || !x) {
		printf("Error: null pointer.\n");
		return 0;
	}
	
	// Compute the LU matrices
	doolittle_decomposition(A, n, piv);
	
	// Allocate a temporary array c of length n to hold intermediate variables
	double* c = (double*)malloc(n * sizeof(double));
	for (int i = 0; i < n; i++) {
		c[i] = b[piv[i]];	// Permute the result vector
	}

	// Forward substitution: solve Ly = Pb = c
	for (int i = 0; i < n; i++) {
		double sum = 0.0;
		for (int j = 0; j < i; j++) {
			sum += A[i * n + j] * c[j];
		}
		c[i] = c[i] - sum;	// Compute y[i]
	}

	// Back substitution: solve Ux = y
	for (int i = n - 1; i >= 0; i--) {
		double sum = 0.0;
		for (int j = i + 1; j < n; j++) {
			sum += A[i * n + j] * x[j];
		}
		x[i] = (c[i] - sum) / A[i * n + i];
	}
	free(c);	// Free memory
	return 1;
}

/**
  * @brief Solve the linear system AX = b using Gaussian elimination with partial pivoting (column pivoting)
  * @param A Matrix of length N*N (stored in row-major order)
  * @param b Right-hand-side vector
  * @param x Result vector
  * @param n Matrix dimension
  * @return Correct or error status
  */
int column_pivoting_gaussian_elimination(double **A, double *b, double *x, int n) {
	int i, j, k;
	double factor, max_val;

	// Check whether the pointer is null
    if (!A || !b || !x) {
        printf("Error: null pointer.\n");
        return 0;
    }
	// Check whether the dimensions match
	if (n <= 0) {
		printf("Error: dimension mismatch.\n");
		return 0;
	}
	for (k = 0; k < n - 1; k++) {
		// Find the maximum in each column
		int max_row = k;
		max_val = fabs(A[k][k]);
		for (i = k + 1; i < n; i++) {
			if (fabs(A[i][k]) > max_val) {
				max_val = fabs(A[i][k]);
				max_row = i;
			}
		}
		// Check whether a zero pivot is produced
		if (max_val < 1e-14) {
			printf("Error: A zero pivot is encountered.\n");
			return 0;
		}
		
		// Swap rows of matrix A
		if (max_row != k) {
			for (j = 0; j < n; j++) {
				double tmp = A[k][j];
				A[k][j] = A[max_row][j];
				A[max_row][j] = tmp;
			}
			
		}
		// Swap entries of the right-hand-side vector
		double tmp = b[k];
		b[k] = b[max_row];
		b[max_row] = tmp;
		
		// Elimination step
		for (i = k + 1; i < n; i++) {
			factor = A[i][k] / A[k][k];
			for (j = k + 1; j < n; j++) {
				A[i][j] -= factor * A[k][j];
			}
			b[i] -= factor * b[k];
			A[i][k] = 0.0;
		}
	}

	// Back substitution
	for (i = n - 1; i >= 0; i--) {
		double sum = 0.0;
		for (j = i + 1; j < n; j++) {
			sum += A[i][j] * x[j];
		}
		if (fabs(A[i][i]) < 1e-14) {
			printf("Error: A zero pivot occurs during back substitution.\n");
			return 0;
		}
		x[i] = (b[i] - sum) / A[i][i];
	}
	return 1;
}

/**
  * @brief Solve the linear system AX = b using Gaussian elimination with complete pivoting
  * @param A[N][N] Matrix of length N*N (stored in row-major order)
  * @param b[N] Right-hand-side vector
  * @param x[N] Result vector
  * @param n Matrix dimension, equal to N
  */
int complete_pivoting_gaussian_elimination(double A[N][N], double b[N], double x[N], int n) {
	int i, j, k;
	double factor;
	double max_val;		// Maximum value during pivoting
	int max_row = 0;	// Row index of the maximum when selecting the column maximum
	int max_col = 0;	// Column index of the maximum when selecting the row maximum
	int col_perm[N] = { 0 };	// Record column swaps

	// Check whether the dimensions match
	if (n <= 0 || n > N) {
		printf("Error: dimension mismatch.\n");
		return 0;
	}

	// Initialize the column permutation
	for (i = 0; i < n; i++) {
		col_perm[i] = i;
	}

	for (k = 0; k < n - 1; k++) {
		max_val = fabs(A[k][k]);
		max_row = k;
		max_col = k;
		for (i = k; i < n; i++) {
			for (j = k; j < n; j++) {
				if (fabs(A[i][j]) > max_val) {
					max_val = fabs(A[i][j]);
					max_row = i;
					max_col = j;
				}
			}
		}

		// Check whether a zero pivot is produced
		if (max_val < 1e-14) {
			printf("Error: A zero pivot is encountered.\n");
			return 0;
		}

		// Swap rows to place the maximum value in the corresponding row
		if (max_row != k) {
			for (j = 0; j < n; j++) {
				double tmp = A[k][j];
				A[k][j] = A[max_row][j];
				A[max_row][j] = tmp;
			}
			// Swap entries of the right-hand-side vector
			double tmp = b[k];
			b[k] = b[max_row];
			b[max_row] = tmp;
		}
		
		// Swap columns to place the maximum value in the corresponding column
		if (max_col != k) {
			for (i = 0; i < n; i++) {
				double tmp = A[i][k];
				A[i][k] = A[i][max_col];
				A[i][max_col] = tmp;
			}
			// Record the column swap
			int tmp = col_perm[k];
			col_perm[k] = col_perm[max_col];
			col_perm[max_col] = tmp;
		}

		// Elimination step
		for (i = k + 1; i < n; i++) {
			factor = A[i][k] / A[k][k];
			for (j = k + 1; j < n; j++) {
				A[i][j] -= factor * A[k][j];
			}
			b[i] -= factor * b[k];
			A[i][k] = 0.0;
		}
	}

	// Back substitution
	for (i = n - 1; i >= 0; i--) {
		double sum = 0.0;
		for (j = i + 1; j < n; j++) {
			sum += A[i][j] * x[j];
		}
		if (fabs(A[i][i]) < 1e-14) {
			printf("Error: A zero pivot occurs during back substitution.\n");
			return 0;
		}
		x[i] = (b[i] - sum) / A[i][i];
	}

	// Restore the original variable order according to the column permutation
	double x_origin[N];
	for (i = 0; i < n; i++) {
		x_origin[col_perm[i]] = x[i];
	}
	for (i = 0; i < n; i++) {
		x[i] = x_origin[i];
	}

	return 1;
}

/**
  * @brief Cholesky decomposition
  * @param A Matrix of length n*n (stored in row-major order)
  *		   Should be a symmetric positive definite matrix
  * @param L Lower triangular matrix obtained from the decomposition
  * @param n Matrix dimension, equal to N
  * @return Correct (1) or error (0) status
  */
int cholesky(double* A, double* L, int n) {
	if (n <= 0) {
		printf("Error: invalid n.\n");
		return 0;
	}
	
	// Check whether the input pointers are null
	if (!A || !L) {
		printf("Error: null pointer.\n");
		return 0;
	}
	
	for (int i = 0; i < n; i++) {
		for (int j = 0; j < n; j++) {
			L[i * n + j] = 0.0;
		}
	}
	for (int i = 0; i < n; i++) {
		double s = A[i * n + i];
		for (int k = 0; k < i; k++) {
			s -= L[i * n + k] * L[i * n + k];
		}
		if (s < 1e-14) {
			printf("Error: The matrix is not positive definite.\n");
			return 0;
		}
		L[i * n + i] = sqrt(s);
		for (int j = i + 1; j < n; j++) {
			double t = A[j * n + i];
			for (int m = 0; m < i; m++) {
				t -= L[j * n + m] * L[i * n + m];
			}
			L[j * n + i] = t / L[i * n + i];
		}
	}
	return 1;
}

/**
  * @brief Solve the linear system Ax = b using Cholesky decomposition
  *		   Used together with the Cholesky decomposition function
  * @param L Lower triangular matrix obtained from the decomposition
  * @param b Right-hand-side vector
  * @param x Matrix solution vector
  * @param n Matrix dimension, equal to N
  * @return Result or failure status
  */
int cholesky_solve(double* L, double* b, double* x, int n) {
	if (n <= 0) {
		printf("Error: invalid n.\n");
		return 0;
	}
	
	// Check whether the input pointers are null
	if (!L || !b || !x) {
		printf("Error: null pointer.\n");
		return 0;
	}

	double* y = (double*)malloc(n * sizeof(double));

	// Forward substitution: Ly = b
	for (int i = 0; i < n; i++) {
		double s = b[i];
		for (int k = 0; k < i; k++) {
			s -= L[i * n + k] * y[k];
		}
		y[i] = s / L[i * n + i];
	}
	// Back substitution
	for (int i = 0; i < n; i++) {
		double s = y[i];
		for (int k = 0; k < i; k++) {
			s -= L[k * n + i] * x[k];
		}
		x[i] = s / L[i * n + i];
	}
	free(y);
	return 1;
}

/**
  * @brief Solve the linear system using the Thomas algorithm
  * @param *a Sub-diagonal (length n, a[0] unused)
  * @param *b Main diagonal (length n)
  * @param *c Super-diagonal (length n, c[n-1] unused)
  * @param *d Right-hand-side vector
  * @param *x Matrix solution vector
  * @param n Matrix dimension, equal to N
  * @return Success or failure status
  */
int thomas_algorithm(double* a, double* b, double* c, double* d, double* x, int n) {
	if (n <= 0) {
		printf("Error: invalid n.\n");
		return 0;
	}
	
	// Check whether the input pointers are null
	if (!a || !b || !c || !d || !x) {
		printf("Error: null pointer.\n");
		return 0;
	}
	
	double* u = (double*)malloc(n * sizeof(double));
	double* y = (double*)malloc(n * sizeof(double));
	if (!u || !y) {
		printf("Error: memory allocation failed.\n");
		free(u);
		free(y);
		return 0;
	}
	u[0] = b[0];
	y[0] = d[0];
	// Forward substitution
	for (int i = 1; i < n; i++) {
		if (fabs(u[i - 1]) < 1e-14) {
			printf("Error: A zero pivot is encountered.\n");
			free(u);
			free(y);
			return 0;
		}
		double l = a[i] / u[i - 1];
		u[i] = b[i] - l * c[i - 1];
		y[i] = d[i] - l * y[i - 1];
	}

	if (fabs(u[n - 1]) < 1e-14) {
		printf("Error: A zero pivot is encountered.\n");
		free(u);
		free(y);
		return 0;
	}
	// Back substitution
	x[n - 1] = y[n - 1] / u[n - 1];
	for (int i = n - 2; i >= 0; i--) {
		x[i] = (y[i] - c[i] * x[i + 1]) / u[i];
	}

	free(u);
	free(y);
	return 1;
}

/**
  * @brief Solve the linear system using banded Gaussian elimination
  * @param A Coefficient matrix (stored densely, but loops are limited to the band)
  * @param b Right-hand-side vector
  * @param x Matrix solution vector
  * @param n Matrix dimension, equal to N
  * @param p Upper bandwidth
  * @param q Lower bandwidth
  * @return Success or failure status
  */
int banded_gaussian_elimination(double** A, double* b, double* x, int n, int p, int q) {
	if (n <= 0) {
		printf("Error: invalid n.\n");
		return 0;
	}

	// Check whether the input pointers are null
	if (!A || !b || !x) {
		printf("Error: null pointer.\n");
		return 0;
	}
	
	for (int k = 0; k < n - 1; k++) {
		if (fabs(A[k][k]) < 1e-14) {
			printf("Error: A zero pivot is encountered.\n");
			return 0;
		}
		// Elimination step
		for (int i = k + 1; i < (k + 1 + q < n ? k + 1 + q : n); i++) {
			double l = A[i][k] / A[k][k];
			for (int j = k + 1; j < (k + 1 + p < n ? k + 1 + p : n); j++) {
				A[i][j] -= l * A[k][j];
			}
			b[i] -= l * b[k];
			A[i][k] = 0.0;
		}
	}
	// Back substitution
	for (int i = n - 1; i >= 0; i--) {
		double sum = b[i];
		for (int j = i + 1; j < (i + p + 1 < n ? i + p + 1 : n); j++) {
			sum -= A[i][j] * x[j];
		}
		if (fabs(A[i][i]) < 1e-14) {
			printf("Error: A zero pivot is encountered.\n");
			return 0;
		}
		x[i] = sum / A[i][i];
	}
	return 1;
}

/**
  * @brief Solve the linear system using the Jacobi iterative method
  * @param *A Coefficient matrix
  * @param *b Right-hand-side vector
  * @param *x Matrix solution vector
  * @param n Matrix dimension, equal to N
  * @param tol Iteration tolerance
  * @param maxit Maximum number of iterations
  * @return Number of iterations or convergence status
  */
int jacobi_iteration_method(double* A, double* b, double* x, int n, double tol, int maxit) {
	if (n <= 0) {
		printf("Error: invalid n.\n");
		return 0;
	}

	// Check whether the input pointers are null
	if (!A || !b || !x) {
		printf("Error: null pointer.\n");
		return 0;
	}

	double* x_new = (double*)malloc(n * sizeof(double));
	if (!x_new) return 0;

	for (int k = 0; k < maxit; k++) {
		for (int i = 0; i < n; i++) {
			double s = b[i];
			for (int j = 0; j < n; j++) {
				if (j != i) {
					s -= A[i * n + j] * x[j];
				}	
			}
			x_new[i] = s / A[i * n + i];
		}
		// Compute the maximum error
		double error = 0.0;
		for (int i = 0; i < n; i++) {
			double diff = fabs(x_new[i] - x[i]);
			if (diff > error) {
				error = diff;
			}
		}
		// Update the solution vector x
		for (int i = 0; i < n; i++) x[i] = x_new[i];
		if (error < tol) {
			free(x_new);
			return k + 1;
		}
	}
	free(x_new);
	return 0;
}

/**
  * @brief Solve the linear system using the Gauss-Seidel iterative method
  * @param *A Coefficient matrix
  * @param *b Right-hand-side vector
  * @param *x Matrix solution vector
  * @param n Matrix dimension
  * @param tol Iteration tolerance
  * @param maxit Maximum number of iterations
  * @return Number of iterations or failure status
  */
int gauss_seidel_iteration_method(double* A, double* b, double* x, int n, double tol, int maxit) {
	if (n <= 0) {
		printf("Error: invalid n.\n");
		return 0;
	}

	// Check whether the input pointers are null
	if (!A || !b || !x) {
		printf("Error: null pointer.\n");
		return 0;
	}
	
	for (int k = 0; k < maxit; k++) {
		double error = 0.0;
		for (int i = 0; i < n; i++) {
			double x_old = x[i];
			double sum = b[i];
			for (int j = 0; j < n; j++) {
				if (j != i) sum -= A[i * n + j] * x[j];
			}
			x[i] = sum / A[i * n + i];
			double diff = fabs(x_old - x[i]);
			if (diff > error) error = diff;
		}
		if (error < tol) return k + 1;
	}
	return 0;
}

/**
  * @brief Solve the linear system using the successive over-relaxation (SOR) iterative method
  * @param *A Coefficient matrix
  * @param *b Right-hand-side vector
  * @param *x Matrix solution vector
  * @param n Matrix dimension
  * @param omega Relaxation factor
  * @param tol Iteration tolerance
  * @param maxit Maximum number of iterations
  * @return Number of iterations or failure status
  */
int SOR_method(double* A, double* b, double* x, int n, double omega, double tol, int maxit) {
	if (n <= 0) {
		printf("Error: invalid n.\n");
		return 0;
	}

	// Check whether the input pointers are null
	if (!A || !b || !x) {
		printf("Error: null pointer.\n");
		return 0;
	}
	
	if (omega < 0.0 || omega > 2.0) {
		printf("Error: The choice of omega will cause the method to fail to converge.");
		return 0;
	}
	for (int k = 0; k < maxit; k++) {
		double error = 0.0;
		for (int i = 0; i < n; i++) {
			double x_old = x[i];
			double sum = b[i];
			for (int j = 0; j < n; j++) {
				if (j != i) sum -= A[i * n + j] * x[j];
			}
			x[i] = (1.0 - omega) * x[i] + omega * sum / A[i * n + i];
			double diff = fabs(x_old - x[i]);
			if (diff > error) error = diff;
		}
		if (error < tol) return k + 1;
	}
	return 0;
}
