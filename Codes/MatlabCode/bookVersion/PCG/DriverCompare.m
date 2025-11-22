% Clear command line window and workspace.
clear;
clc;

%% Initialization and Parameters

% Discretization size.
n = 63;

% Grid spacing.
h = 1/(n+1);
hSquared = h*h;

% Maximum iterations for solvers.
maxIter = n;

% Tolerance for convergence.
tol = 1e-07;

%% Problem Setup

% Spatial grid (interior points).
x = linspace(h,1.0-h,n)';

% Discrete Laplacian matrix A.
A = gallery('tridiag',n,-1.0/hSquared,...
            2.0/hSquared,-1.0/hSquared);

% Exact solution.
wExact = exp(sin(3.0*pi*x))-1.0;

% Right-hand side vector f = A*wExact.
f = A*wExact;

% Initialize starting guess w (random).
SEED = 1234;
rng(SEED);
w = rand(n,1)-0.5;

%% Running Solvers

% Conjugate Gradient (CG).
[xCG,iStopCG,errCG] = PCG(A,w,f,wExact,maxIter,tol,...
                          @PrecIdentity);

% Steepest Descent (SD).
[xSD,iStopSD,errSD] = PSD(A,w,f,wExact,maxIter,tol,...
                          @PrecIdentity);

% Richardson iteration.
omega = 0.25*hSquared;
[xR,iStopR,errR] = Richardson(A,w,f,wExact,...
                              maxIter,tol,omega);

%% Plotting Convergence History

% Plotting range.
plotRange = maxIter;

% Create figure and plot.
figure(1);
plot(2:plotRange,errCG(2:plotRange),'ro-',...
     2:plotRange,errSD(2:plotRange),'bx-',...
     2:plotRange,errR(2:plotRange),'k*-');

legend('CG','SD','Richardson $\omega = h^2/4$',...
  'Interpreter','latex');
grid on;

%% Save Plot

% Define output filename.
printStr = 'ComparePCG.pdf';
print(figure(1),printStr,'-dpdf');