%
% poisson1dMG.m
%
% Multigrid calling script for solving the 1D Poisson
% equation
%
%   -u'' = f
%
% on an interval with homogeneous Dirichlet boundary
% conditions.
%
%% Initialization and Parameter

% Clear command line window and workspace.
clear; clc;

% Tolerance for the norm of the exact error.
tol = 1.0e-09;

% Number of interior nodes at the finest level.
nL = 255;

% Finest level index (levels 0 through L).
L = 7;

validateattributes(nL,{'numeric'},{'scalar','integer','positive','finite'});
validateattributes(L,{'numeric'},{'scalar','integer','nonnegative','finite'});

% Define the grid spacing at the finest level.
hL = 1/(nL+1);

% Parameters for the multigrid solver.
p     = 1;
m1    = 3;
m2    = 3;
omega = 2/3;
kMax  = 100;

%% Setting up the multigrid solver

% Check mesh coarsening.
nl = nL;
for k = L-1:-1:0
  if nl < 3 || mod(nl+1,2) ~= 0
    error('Each coarsening needs an odd number of at least 3 interior nodes.');
  end
  nl = (nl+1)/2-1;
end

% Give a random initial guess.
rng(1234);
u = rand(nL,1)-0.5;

% Construct the exact solution and necessary forcing 
% vector.
x = linspace(hL,1.0-hL,nL)';
AL = gallery('tridiag',nL,-1.0/hL,2.0/hL,-1.0/hL);
uExact = exp(sin(3.0*pi*x))-1.0;
f = AL*uExact;

% Store parameters in a struct.
MGParam.nL = nL;
MGParam.L = L;
MGParam.p = p;
MGParam.m1 = m1;
MGParam.m2 = m2;
MGParam.omega = omega;
MGParam.tol = tol;
MGParam.kMax = kMax;

%% Calling the multigrid solver

tic
[u,errVals,kStop] = multiGridSolver(u,f,MGParam,uExact);
toc

finalErr = norm(uExact-u,2);
fprintf('\nFinal error in the Euclidean norm = %g\n',finalErr);

%% Plotting the numerical solution and error plots

figure(1)
clf
plot([0;x;1],[0;u;0],'k-','LineWidth',1.5)
xlabel('$x$','Interpreter','latex');
ylabel('$u_L(x)$','Interpreter','latex');
title(['Finite Element Approximation of the ',...
       'Poisson Equation']);
axis([0.0,1.0,-1.0,2.0])
printstr = strcat('Solution_nL_',num2str(nL),'.pdf');
exportgraphics(gca,printstr)

if kStop == 0
  haveFit = false;
  fprintf('No iterations were performed. Skipping the convergence plot.\n');
  return
end

figure(2)
clf

semilogy(1:kStop,errVals(1:kStop,3),'bo','LineWidth',1.5,...
  'DisplayName','$\left\|{\bf u}_L^{\rm E}-{\bf u}_L^k\right\|_L$')
hold on
semilogy(1:kStop,errVals(1:kStop,2),'rs','LineWidth',1.5,...
  'DisplayName','$\left\|{\bf u}_L^k-{\bf u}_L^{k-1}\right\|_L$')
semilogy(1:kStop,errVals(1:kStop,1),'gd','LineWidth',1.5,...
  'DisplayName','$\left\|{\bf r}_L^k\right\|_L$')

% Fit the last four exact errors only if their logarithms exist.
haveFit = kStop >= 4 && all(isfinite(errVals(kStop-3:kStop,3)))...
          && all(errVals(kStop-3:kStop,3) > 0);
if haveFit
  kv = kStop-3:kStop;
  le = log(errVals(kv,3));
  p1 = polyfit(kv,le,1);
  rate = exp(p1(1));
  p1k = polyval(p1,1:kStop);
  semilogy(1:kStop,exp(p1k),'-k','DisplayName','log-linear fit')
end

xlabel('$k$','Interpreter','latex');
title('Multigrid Iteration Errors',...
      'Interpreter','latex');
legend('show','Interpreter','latex');
labels = {['$m_1 = $ ',num2str(m1)]; ...
          ['$m_2 = $ ',num2str(m2)]; ...
          ['$p = $ ',num2str(p)]; ...
          ['$\omega = $ ',num2str(omega)]};
if haveFit
  labels = [{['$\gamma_{\rm comp} = $ ',num2str(rate,'%10.5e')]}; labels];
end
text(0.06,0.08,labels,'Units','normalized','VerticalAlignment','bottom',...
  'FontSize',14,'Interpreter','latex');
printstr = strcat('Err_nL_',num2str(nL),'_m1_',...
  num2str(MGParam.m1),'.pdf');
grid on
grid minor
exportgraphics(gca,printstr)
hold off
