function [lambda1, x1] = pm2(A, x0)
% pm2.m
% Finds the dominant eigenvalue and eigenvector - Scaled Power Method - Version 2 (SPM2).
% Inputs:
%   A  - (3x3) matrix
%   x0 - (3x1) initial guess for the eigenvector
%
% Outputs:
%   lambda1 - dominant eigenvalue of A
%   x1      - corresponding eigenvector

    % Check A is 3x3
    [rowsA, colsA] = size(A);

    if rowsA ~= 3 || colsA ~= 3
        error('Matrix A must be 3x3');
    end
    
    % Check x0 dimensions
    [rowsx, colsx] = size(x0);

    % If x0 is a row vector, convert it to column
    if rowsx == 1 && colsx == 3
        x0 = x0';
        [rowsx, colsx] = size(x0);
    end

    if rowsx ~= 3 || colsx ~= 1
        error('Initial vector x0 must be a 3x1 column vector (or 1x3 row vector).');
    end

    % Checks x0 is not a zero vector
    if all(x0 == 0)
        error('Initial vector x0 must not be the zero vector.');
    end

    % Initialise iteration
    % Start with a scaled version of x0
    y_old = x0;
    m = max(abs(y_old));  % Intial scaling value
    y_old = y_old / m;    % Intialise difference to enter loop

    % Set Up Iteration controls
    max_iter = 1000;       % Maximum iterations allowed
    iter    = 0;           % Iteration counter
    difference = ones(3,1); % Intialize difference to enter loop

    % Scaled Power Method V2
    while max(abs(difference)) > eps && iter < max_iter

        % Matrix multiplication
        x_new = A * y_old;

        % Find max absolute value for scaling 
        m = max(abs(x_new));

        % Scale to get the new eigenvector estimate
        y_new = x_new / m;

        % Calculate difference for the convergence check
        difference = y_new - y_old;

        % Update for next iteration
        y_old = y_new;
        iter  = iter + 1;

    end

    % Output results
    lambda1 = m;  % Dominant eigenvalue - Final scaling value
    x1 = y_old;  % Corresponding eigenvector

end
