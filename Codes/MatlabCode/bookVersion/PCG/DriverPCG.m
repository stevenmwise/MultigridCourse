%% Initialization and Problem Setup

% Clear workspace and command window.
clear;
clc;

% Discretization parameter.
n = 63;

% Grid spacing.
h = 1/(n+1);
hSquared = h*h;

% Maximum iterations and tolerance for PCG.
kMax = 30000;
tol = 1e-08;

% Preallocate error history and iteration count arrays.
% +1 to accommodate err(1) as initial
errVals = zeros(kMax+1,2);
kStop = zeros(2,1);

% Create spatial grid (interior points only).
x = linspace(h,1.0-h,n)';

% Create the discrete Laplacian matrix A (scaled).
A = gallery('tridiag',n,-1.0/hSquared,...
            2.0/hSquared,-1.0/hSquared);

% Define the exact solution.
wExact = exp(sin(3.0*pi*x))-1.0;

% Calculate the right-hand side vector f = A*wExact.
f = A*wExact;

% Set random seed for reproducible initial guess.
SEED = 1234;
rng(SEED);

% Initialize starting guess w (random).
w = rand(n,1)-0.5;

%% PCG Runs and Data Collection

% Run PCG with Identity Preconditioner (Standard CG).
[~,kStop(1,1),currentErr] = PCG(A,w,f,wExact,...
                                kMax,tol,@PrecIdentity);
errVals(1:kStop(1,1),1) = currentErr;

% Report results for Identity Preconditioner.
fprintf('Identity Prec: %d iterations, final error = %.4e\n',...
  kStop(1,1)-1,errVals(kStop(1,1),1)); 

% Define Richardson Preconditioner handle.
PrecRichardson = @(z) PrecRichardsonDriver(4.0*h,z);

% Run PCG with Richardson Preconditioner.
[~,kStop(2,1),currentErr] = PCG(A,w,f,wExact,...
                                kMax,tol,PrecRichardson);
errVals(1:kStop(2,1),2) = currentErr;

% Report results for Richardson Preconditioner.
fprintf(['Richardson Prec: %d iterations, ',...
         'final error = %.4e\n'],kStop(2,1)-1,...
         errVals(kStop(2,1),2));

%% Plotting Results

% Create figure for convergence history.
figure;

% Plot error history for Identity Preconditioner.
% kStop is the length of errVals including initial error.
semilogy(0:kStop(1,1)-1,errVals(1:kStop(1,1),1),'r-',...
         'LineWidth',10.0);
grid on;
hold on;

% Plot error history for Richardson Preconditioner.
semilogy(0:kStop(2,1)-1,errVals(1:kStop(2,1),2),'b-',...
         'LineWidth',5.0);

% Add plot labels and title.
xlabel('$k$ (Iterations)','Interpreter','latex');
ylabel('$\|e_k\|_2$','Interpreter','latex');
title('PCG Iteration Errors','Interpreter','latex');

% Add legend.
legend('Identity Preconditioner',...
       'Richardson Preconditioner','Interpreter','latex');

% Save the figure.
fileName = 'PCGErrors.pdf';
exportgraphics(gca,fileName);
hold off;


function p = PrecIdentity(zIn)

% Identity preconditioner (P=I).
p = zIn;

end

function p = PrecRichardsonDriver(omegaIn,zIn)

% Simple Richardson preconditioner (P = omega*I).
p = omegaIn*zIn;

end