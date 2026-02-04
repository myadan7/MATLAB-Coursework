function [lambda, X] = eigsolve(A)
% eigsolve.m
% Computes all three eigenvalues and eigenvectors of a 3x3 symmetric matrix
%
% Inputs:
%   A      - 3x3 symmetric matrix
%
% Outputs:
%   lambda - 3x1 vector of eigenvalues
%   X      - 3x3 matrix with eigenvectors as columns

    % Checks A is 3x3
    [rowsA, colsA] = size(A);

    if rowsA ~= 3 || colsA ~= 3
        error('Matrix A must be 3x3');
    end

    % Check matrix is symmetric
    if ~isequal(A, A')
        error('Matrix A must be symmetric');
    end

    % Setting the intial guess vector
    x0 = [1; 1; 1];            % Starting vector for both methods
 
    % Step 1. Find first eigenpair using pm2
    [lambda1, x1] = pm2(A, x0); % Dominant eigenvalue and eigenvector

    % Step 2. Find second eigenpair using pm1
    [lambda2, x2] = pm1(A, lambda1, x0);   % Using deflation and SMP1

    % Step 3. Calculate third eigenvalue using the in-built trace property
    trA = trace(A);                   % Sum of diagonal elements
    lambda3 = trA - lambda1 - lambda2; % Equation is Trace = sum of eigenvalues

    % Step 4. Find the third eigenvector using the null space property
    I = eye(3);              % 3x3 identity matrix
    N = null(A - lambda3*I); % Null space of (A - λ₃I)
    
    % Check for empty null space
    if isempty(N)
        % Use cross product for symmetric matrices
        x3 = cross(x1, x2);    % Perpendicular vector produced to both 
    else
        % Extracts first column from null space
        x3 = N(:,1);
    end
    
    % Normalize the third eigenvector
    x3 = x3 / norm(x3);

    % Output results 
    lambda = [lambda1; lambda2; lambda3]; % Column vector of eigenvalues
    X      = [x1, x2, x3]; % Matrix with eigenvectors as columns

end
