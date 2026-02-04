% convergence comparison on smp1 and smp2

clc
clear
close all

% Testing matrix we have used
A = [5 1 0
     1 6 1
     0 1 6];

% Starting vector
x0 = [1; 1; 1];

% SMP2
% Initialisation (taken from SMP2)
y_old = x0;
m = max(abs(y_old));
y_old = y_old / m;

% Setting up the iteration
max_loops = 1000;
count_spm2 = 0;
change = ones(3,1);
errors_spm2method = [];

% SMP2 loop
while max(abs(change)) > eps && count_spm2 < max_loops

    % Matrix multiplication
    temp = A * y_old;
    
    % Find scaling value
    m = max(abs(temp));
    
    % Scale the vector
    y_new = temp / m;
    
    % Calculating difference
    change = y_new - y_old;
    
    % Store error
    errors_spm2method = [errors_spm2method; norm(change)];
    
    % Update for next iteration
    y_old = y_new;
    count_spm2  = count_spm2  + 1;
end

eigen_method2 = m;

% SMP1
% Initalizing SMP1
x_old = x0 / norm(x0);

% Setting up the iteration
max_loops = 1000;
count_spm1 = 0;
change = ones(3,1);
errors_spm1method = [];

% SMP1 loop

while max(abs(change)) > eps && count_spm1 < max_loops
    % Multiply by matrix A
    y = A * x_old;
    
    % Normalize by vector length
    x_new = y / norm(y);
    
    % Calculate difference
    change = x_new - x_old;
    
    % Store error
    errors_spm1method = [errors_spm1method; norm(change)];
    
    % Update for the next iteration
    x_old = x_new;
    count_spm1  = count_spm1  + 1;

end 

% Using the rayleigh quotient to get the eigenvalue
eigen_method1 = (x_old' * A * x_old) / (x_old' * x_old);

% Results
disp(' ')
disp(['SMP2 iterations: ', num2str(count_spm2)])
disp(['SMP1 iterations: ', num2str(count_spm1)])
disp(' ')

% Creating the plot
figure
semilogy(1:length(errors_spm2method), errors_spm2method, 'b-o')
hold on
semilogy(1:length(errors_spm1method), errors_spm1method, 'r-s')
xlabel('Iteration k')
ylabel('Error ||x_{k+1} - x_k||')
title('Convergence Comparison of SMP1 and SMP2')
legend('SPM2', 'SPM1')
grid on