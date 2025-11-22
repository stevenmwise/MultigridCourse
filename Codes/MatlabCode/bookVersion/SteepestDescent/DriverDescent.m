%
% DriverDescent.m
%
% Demonstration script for solving the linear system
%
%   Ax = f
%
% using the Preconditioned Steepest Descent (PSD) method.
%
%% Initialization and Parameter

% Clear command line window and workspace.
clear;
clc;


% Define rotation angle.
theta = 2.000116726443145e-01;

% Define rotation matrix.
rot = [cos(theta),sin(theta);-sin(theta),cos(theta)];

% Define the matrix A for the quadratic form A*x = f.
A = [1,0;0,10];
A = rot'*A*rot;

% Define the right-hand side vector f.
f = [1;1];

% Calculate the exact solution.
uExact = A\f;

% Define the quadratic function 
% phi(x,y) = 0.5*x'*A*x - f'*x.
phi = @(x,y,A,f)...
      0.5*A(1,1)*x.^2+0.5*A(2,2)*y.^2+A(1,2)*x.*y...
      -f(1)*x-f(2)*y;

%% Plotting and Visualization Setup

% Create mesh for contour plot.
[X,Y] = meshgrid(1:0.005:2.1,0:0.005:1.1);

% Evaluate the quadratic function on the mesh.
contourVals = phi(X,Y,A,f);

% Create figure window and plot contours.
fg = figure(1);
contour(X,Y,contourVals,100);
grid on;
hold on;

% Plot the exact solution.
plot(uExact(1),uExact(2),'ro');
hold on;

%% Iterative Solution (Steepest Descent)

% Initial guess for the solution.
u = [2;1];

% Maximum number of iterations.
maxIter = 2000;

% Tolerance for convergence.
tol = 1e-06;

% Flag to indicate if solution converged.
converged = false;

for i = 1:maxIter

  % Perform one step of Preconditioned Steepest Descent.
  uNew = PSD(A,u,f,uExact,1,1e-3,@PrecIdentity);

  % Plot the step taken in this iteration.
  plot([u(1),uNew(1)],[u(2),uNew(2)],'rx-');
  hold on;

  % Calculate and print the norm of the error.
  nError = norm(uNew-uExact);
  fprintf('Iteration %d: Error Norm = %.4e\n',i,nError);

  % Check for convergence.
  if nError<tol
    fprintf('Solution found after %d iterations!\n',i);
    converged = true;
    u = uNew;
    break;
  end

  % Update u for the next iteration.
  u = uNew;
end

% Final error calculation and reporting.
if converged == false
  fprintf(['Solution did not converge after %d ',...
           'iterations.\n'], maxIter);
end
finalError = norm(u-uExact);
fprintf('\nFinal error norm = %g\n',finalError);

%% Save Plot and Clean Up

% Save the figure as a PDF.
print(fg,'SteepestDescent.pdf','-dpdf');

hold off;