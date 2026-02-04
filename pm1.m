function [lambda2, x2] = pm1(A, lambda1, x0)
% pm1.m
% Finds the second eigenvalue and eigenvector using deflation & SMP1
%
% Inputs:
%   A       - 3x3 original symmetric matrix
%   lambda1 - first eigenvalue from pm2
%   x0      - 3x1 initial guess for the second eigenvector
%
% Outputs:
%   lambda2 - second eigenvalue of A via Rayleigh quotient
%   x2      - corresponding normalised eigenvector

    % Checks A is 3x3
    [rowsA, colsA] = size(A);

    if rowsA ~= 3 || colsA ~= 3
        error('Matrix A must be 3x3');
    end

    % Check matrix is symmetric
    if ~isequal(A, A')
        error('Matrix A must be symmetric');
    end

    % Checks lambda1 is a scalar value
    if ~isscalar(lambda1)
        error('lambda1 must be a scalar');
    end

    % Checks x0 dimensions
    [rowsx, colsx] = size(x0);

    % If x0 is a row vector, convert it to a column vector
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

    % Form deflated matrix B using the deflation formula
    I = eye(3);          % 3x3 identity matrix
    B = A - lambda1 * I; % Deflated matrix B = A - λ₁I

    % Initialise iteration with normalised x0
    x_old = x0 / norm(x0);

    % Set Up Iteration controls
    maxIter = 1000;      % Maximum iterations allowed
    iter    = 0;         % Iteration counter
    diff    = ones(3,1); % Intialise difference to enter loop

    % Scaled Power Method V1
    while max(abs(diff)) > eps && iter < maxIter

        % Multiply by deflated matrix B
        y = B * x_old;

        % Checks for zero vector - verifying any convergence issues
        if norm(y) == 0
            error('SPM1 failed: vector became zero during iteration.');
        end

        % Normalise by vector length - SMP1
        x_new = y / norm(y);

        % Calculate the difference for the convergence check
        diff = x_new - x_old;

        % Update for next iteration
        x_old = x_new;
        iter  = iter + 1;

    end

    % Output results
    x2 = x_old;                            % Normalised eigenvector 
    lambda2 = (x2' * A * x2) / (x2' * x2); % Rayleigh quotient for lambda2 on original Matrix A

end
