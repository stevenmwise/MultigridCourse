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
% Include the initial error in row 1.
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
[~,kStop(1),currentErr] = PCG(A,w,f,wExact,...
                                kMax,tol,@PrecIdentity);
errVals(1:kStop(1)+1,1) = currentErr;

% Define Richardson Preconditioner handle.
PrecRichardson = @(z) PrecRichardsonDriver(4.0*h,z);

% Run PCG with Richardson Preconditioner.
[~,kStop(2),currentErr] = PCG(A,w,f,wExact,...
                                kMax,tol,PrecRichardson);
errVals(1:kStop(2)+1,2) = currentErr;

% The scalar preconditioner leaves the exact-arithmetic CG iterates unchanged.
names = {'Identity','Richardson'};
for i = 1:2
  finalError = errVals(kStop(i)+1,i);
  fprintf('%s Prec: %d updates, final error = %.4e',names{i},kStop(i),finalError);
  if finalError > tol
    fprintf(' (tolerance not reached)');
  end
  fprintf('\n');
end

%% Plotting Results

% Create figure for convergence history.
figure;

% Plot error history for Identity Preconditioner.
% The first history entry corresponds to k = 0.
h1 = plot(0:kStop(1),errVals(1:kStop(1)+1,1),'r-',...
         'LineWidth',2.5);
grid on;
hold on;

% Plot error history for Richardson Preconditioner.
h2 = plot(0:kStop(2),errVals(1:kStop(2)+1,2),'b--',...
         'LineWidth',1.5);

% A zero-update history contains only the initial point.
if all(kStop == 0)
  set([h1,h2],'Marker','o');
end
if all([errVals(kStop(1)+1,1),errVals(kStop(2)+1,2)] > 0)
  set(gca,'YScale','log');
end

% Add plot labels and title.
xlabel('$k$ (Iterations)','Interpreter','latex');
ylabel('$\|e_k\|_2$','Interpreter','latex');
title('PCG Iteration Errors','Interpreter','latex');

% Add legend.
legend('Identity Preconditioner',...
       'Richardson Preconditioner','Interpreter','latex',...
       'Location','southwest');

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