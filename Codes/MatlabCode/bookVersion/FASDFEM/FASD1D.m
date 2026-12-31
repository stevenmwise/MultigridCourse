%
% FASD1D.m
%
% Calling script for solving the 1D nonlinear elliptic
% equation
%
%   -u'' + u^3 = f
%
% on the unit interval [0,1] with homogeneous Dirichlet 
% boundary conditions using the FASD 
% (Fast Subspace Descent) method.
%
%% Initialization and Parameter

% Clear command line window and workspace.
clear; clc; close all;

% Tolerance for the norm of the error.
tol = 1.0e-09;

% Number of interior grid points on the fine level.
% Require at least one interior point on the coarse level.
nf = 999;
if nf < 3 || mod(nf+1,2) ~= 0
  error('nf must be odd and at least 3.');
end

% Fine grid mesh size.
hf = 1.0/(nf+1);

% Define the exact discrete solution on the fine level.
xE = linspace(0,1,nf+2)';
x = xE(2:nf+1);
uExact = exp(sin(3.0*pi*x))-1.0;

% Maximum number of iterations.
maxIter = 100;

%% Setting up the Solver

fprintf('Using nf = %d interior points.\n',nf);

% Manufacture the source term vector from uExact.
ff = NLOperator(uExact,hf);

% Initial Guess.
uf = zeros(nf,1);

%% Calling the Nonlinear Solver

tic;
[uf,errVals,kStop] = FASDSolver(uf,ff,hf,uExact,...
                                maxIter,tol);
solveTime = toc;
fprintf('Solver finished in %.4f seconds.\n',solveTime);

% Calculate final error.
finalErrL2 = norm(uf-uExact,2);
fprintf('Final L2 error = %g\n',finalErrL2);

%% Plotting

% Add boundary points (zeros) back for plotting solution.
ufE = [0;uf;0];

% Get exact solution on full fine grid for plotting.
uExactE = [0;uExact;0];

figure;
plot(xE,uExactE,'r-','LineWidth',2,'DisplayName',...
  'Exact Solution');
hold on;
plot(xE,ufE,'b--','LineWidth',1.5,'DisplayName',...
  'Computed Solution');
hold off;
xlabel('x');
ylabel('u(x)');
title(sprintf('Computed vs Exact (nf = %d)',nf));
legend('show','Location','best');
grid on;

% Plot convergence history.
figure;

semilogy(...
  1:kStop,errVals(1:kStop,1),'bo','LineWidth',1.5,...
  'DisplayName',...
  '$\| \mathbf{u}_1^E - \mathbf{u}_1^k \|_1$');
hold on;
semilogy(...
  1:kStop,errVals(1:kStop,2),'kd','LineWidth',1.5,...
  'DisplayName','$\|  \mathbf{r}_1^k \|_1$');
hold on;
semilogy(...
  1:kStop,errVals(1:kStop,3),'rs','LineWidth',1.5,...
  'DisplayName','$\| \alpha_0^1\mathrm{P}_0\mathbf{s}_0^1 \|_1$');

% Estimate the rate of contraction based on exact error.
haveFit = kStop>=4 && all(isfinite(errVals(kStop-3:kStop,1)))...
          && all(errVals(kStop-3:kStop,1)>0);
if haveFit
  kv = kStop-3:kStop;
  le = log(errVals(kv,1));
  p1 = polyfit(kv,le,1);
  rateError = exp(p1(1));
  p1k = polyval(p1,1:kStop);
  semilogy(1:kStop,exp(p1k),'-k','DisplayName',...
    'log-linear fit');
end

xlabel('$k$','Interpreter','latex');
title('FASD Iteration Errors');
legend('show','Location','North East',...
  'Interpreter','latex');
grid on;

% Add contraction factor at bottom left.
if haveFit
  text(1,errVals(kStop-1,1),...
    strcat('$\gamma_{\rm comp} = $ ',...
    num2str(rateError,'%.5e')),...
    'FontSize',12,'Interpreter','latex');
end
hold off;

% Print contraction factor.
if haveFit
  fprintf('Error contraction factor = %g\n',rateError);
end