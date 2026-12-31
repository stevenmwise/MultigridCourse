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

% Report each solver's final iterate, even when the plot stops earlier.
names = {'CG','SD','Richardson'};
counts = [iStopCG,iStopSD,iStopR];
errors = [norm(wExact-xCG),norm(wExact-xSD),norm(wExact-xR)];
for i = 1:3
  fprintf('%s: %d updates, final error = %.4e',names{i},counts(i),errors(i));
  if errors(i) > tol
    fprintf(' (tolerance not reached)');
  end
  fprintf('\n');
end

%% Plotting Convergence History

% CG and Richardson store the initial error. SD starts at update 1.
plotRange = min([iStopCG,iStopSD,iStopR]);
j = 1:plotRange;
figure(1);
clf;
if plotRange > 0
  plot(j,errCG(j+1),'ro-',j,errSD(j),'bx-',j,errR(j+1),'k*-');
  legend('CG','SD','Richardson $\omega = h^2/4$',...
    'Interpreter','latex');
else
  text(0.5,0.5,'No common updates','HorizontalAlignment','center');
end
xlabel('Iteration k');
ylabel('Euclidean error norm');
grid on;

%% Save Plot

% Define output filename.
printStr = 'ComparePCG.pdf';
exportgraphics(gca,printStr,'ContentType','vector');