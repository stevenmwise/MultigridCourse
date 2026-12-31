%
% poisson1dTG.m
%
% Two-grid calling script for solving the 1D Poisson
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
n1 = 255;

validateattributes(n1,{'numeric'},{'scalar','integer','finite'});
if n1 < 3 || mod(n1+1,2) ~= 0
  error('The fine grid needs an odd number of at least 3 interior nodes.');
end

% Define the grid spacing.
h1 = 1/(n1+1);

% Parameters for the two-grid solver.
m1    = 3;
omega = 2/3;
kMax  = 100;

%% Setting up the solver

% Seed a random initial guess.
rng(1234);
u = rand(n1,1)-0.5;

% Construct the exact solution and necessary forcing 
% vector.
x = linspace(h1,1.0-h1,n1)';
A1 = gallery('tridiag',n1,-1.0/h1,2.0/h1,-1.0/h1);
uExact = exp(sin(3.0*pi*x))-1.0;
f = A1*uExact;

%% Calling the two-grid solver

tic
[u,errVals,kStop] = twoGridSolver(u,f,n1,m1,omega,...
                                  kMax,tol,uExact);
toc

finalErr = norm(uExact-u,2);
fprintf('\nFinal error in the Euclidean norm = %g\n',finalErr);

%% Plotting the numerical solution and error plots

figure(1)
clf
plot([0;x;1],[0;u;0],'k-','LineWidth',1.5)
xlabel('$x$','Interpreter','latex');
ylabel('$u_1(x)$','Interpreter','latex');
title(['Finite Element Approximation of the ',...
       'Poisson Equation']);
axis([0.0,1.0,-1.0,2.0])
printstr = strcat('Solution_n1_',num2str(n1),'.pdf');
exportgraphics(gca,printstr)

if kStop == 0
  haveFit = false;
  fprintf('No iterations were performed. Skipping the convergence plot.\n');
  return
end

figure(2)
clf
semilogy(1:kStop,errVals(1:kStop,3),'bo','LineWidth',1.5,...
  'DisplayName','$\left\|{\bf u}_1^{\rm E}-{\bf u}_1^k\right\|_1$')
hold on
semilogy(1:kStop,errVals(1:kStop,2),'rs','LineWidth',1.5,...
  'DisplayName','$\left\|{\bf q}_1^{(1)}\right\|_1$')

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
title('Two-grid Iteration Errors');
legend('show','Interpreter','latex');
labels = {['$m_1 = $ ',num2str(m1)]; ...
          ['$\omega = $ ',num2str(omega)]};
if haveFit
  labels = [{['$\gamma_{\rm comp} = $ ',num2str(rate,'%10.5e')]}; labels];
end
text(0.06,0.08,labels,'Units','normalized','VerticalAlignment','bottom',...
  'FontSize',14,'Interpreter','latex');
printstr = strcat('Err_n1_',num2str(n1),'_m1_',...
  num2str(m1),'_omega_',num2str(omega),'.pdf');
grid on
grid minor
exportgraphics(gca,printstr)
hold off
