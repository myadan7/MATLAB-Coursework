# Eigenvalue Solver - MATLAB Implementation

A MATLAB implementation of iterative numerical methods for computing eigenvalues and eigenvectors of symmetric 3×3 matrices.

![MATLAB](https://img.shields.io/badge/MATLAB-R2023a-orange?style=for-the-badge&logo=mathworks)

## 📋 Overview

This project implements two scaled power methods for eigenvalue computation:
- **Scaled Power Method Version 2 (SPM2)** - Computes dominant eigenvalue
- **Scaled Power Method Version 1 (SPM1)** - Computes second eigenvalue using matrix deflation
- **Complete Eigensolver** - Calculates all three eigenpairs of a 3×3 symmetric matrix

## 🚀 Features

- Iterative eigenvalue computation with machine precision convergence
- Matrix deflation for finding multiple eigenvalues
- Robust input validation and error checking
- Symmetry verification for input matrices
- Rayleigh quotient calculation
- Null space computation for third eigenvector

## 📁 Files

- `pm2.m` - Scaled Power Method Version 2 implementation
- `pm1.m` - Scaled Power Method Version 1 with deflation
- `eigsolve.m` - Complete eigensolver for all three eigenpairs
- *(Additional file if you have 4)*

## 🛠️ Usage

### Calculate Dominant Eigenvalue (SPM2)
```matlab
A = [4 1 2; 1 5 3; 2 3 6];  % Symmetric matrix
x0 = [1; 1; 1];              % Initial guess
[lambda1, x1] = pm2(A, x0);
```

### Calculate Second Eigenvalue (SPM1)
```matlab
[lambda2, x2] = pm1(A, lambda1, x0);
```

### Calculate All Eigenpairs
```matlab
[lambda, X] = eigsolve(A);
% lambda: 3×1 vector of eigenvalues
% X: 3×3 matrix with eigenvectors as columns
```

## 📊 Algorithm Details

### Scaled Power Method Version 2 (SPM2)
1. Iterates until convergence to machine precision (eps)
2. Scales eigenvector using largest component
3. Returns final scaling value as eigenvalue
4. Maximum 1000 iterations with termination condition

### Scaled Power Method Version 1 (SPM1)
1. Computes deflated matrix B = (A - λ₁I)
2. Applies power iteration on deflated matrix
3. Calculates eigenvalue using Rayleigh quotient
4. Normalizes resulting eigenvector

### Complete Eigensolver
1. Uses SPM2 for first eigenpair (λ₁, x₁)
2. Uses SPM1 for second eigenpair (λ₂, x₂)
3. Computes λ₃ from trace: λ₃ = trace(A) - λ₁ - λ₂
4. Finds x₃ using null space: x₃ = null(A - λ₃I)

## ⚙️ Requirements

- MATLAB R2020a or later
- No additional toolboxes required

## 🧪 Testing

Generate test matrices using:
```matlab
rng(seed);  % Set random seed for reproducibility
A = rand(3);
A = A + A';  % Make symmetric
A = A / 2;

[lambda, X] = eigsolve(A);

% Verify results
A * X(:,1) - lambda(1) * X(:,1)  % Should be near zero
```

## 📝 Technical Notes

- Convergence criterion: `max(abs(x_new - x_old)) < eps`
- All matrices must be symmetric (checked in eigsolve.m)
- Eigenvectors are normalized to unit length
- Handles edge cases with maximum iteration limit
