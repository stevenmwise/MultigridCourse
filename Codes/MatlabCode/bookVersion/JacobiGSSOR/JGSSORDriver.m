%
% JGSSORDriver.m
%
% Calling script for solving the 1D Poisson equation
%
%   -u'' = f
%
% on an interval with homogeneous Dirichlet boundary 
% conditions using three classical iterative methods: 
% Jacobi, Gauss-Seidel, and Successive Over-Relaxation.
% The script compares convergence rates and iteration
% counts for all three methods.
%
%% Initialization and Parameters

% Clear command line window and workspace.
clear; clc;

n = 31;
h = 1/(n+1);
h2 = h*h;
kMax = 30000;
tol = 1e-07;

errVals = zeros(kMax,3);
kStop = zeros(3,1);

% Store variables in a parameter structure.
iterParam.n = n;
iterParam.h = h;
iterParam.h2 = h2;
iterParam.kMax = kMax;
iterParam.tol = tol;

% Construct the right-hand-side vector, f.
x = linspace(h,1.0-h,n)';
A = gallery('tridiag',n,-1.0/h2,2.0/h2,-1.0/h2);
wExact = exp(sin(3.0*pi*x))-1.0;
f = A*wExact;

% Initialize w.
SEED = 1234;
rng(SEED);
wInitial = rand(n,1)-0.5;
w = wInitial;

% Jacobi iteration loop.
[w,errVals(:,1),kStop(1)] = Jacobi(f,w,wExact,iterParam);

% Use the same initial guess for each method.
w = wInitial;

% Gauss-Seidel iteration loop.
[w,errVals(:,2),kStop(2)] = GaussSeidel(f,w,wExact,...
                                        iterParam);

% Use the same initial guess for each method.
w = wInitial;

% SOR iteration loop.
[w,errVals(:,3),kStop(3)] = SOR(f,w,wExact,iterParam);

% Get contraction rates.
[rate] = contractionRates(errVals,kStop);

% Count only completed sweeps. An initial guess can already meet tol.
methods = {'Jacobi','Gauss-Seidel','SOR'};
for i = 1:3
  finalError = norm(wExact-wInitial,2);
  if kStop(i) > 0
    finalError = errVals(kStop(i),i);
  end
  fprintf('%s: %d sweeps, final error = %.5e',methods{i},kStop(i),finalError);
  if finalError > tol
    fprintf(' (tolerance not reached)');
  end
  fprintf('\n');
end

% Plot the errors, including single sweeps and exact zeros.
figure(1)
clf
if any(kStop)
  styles = {'b-','r-','k-'};
  positiveErrors = true;
  for i = 1:3
    k = 1:kStop(i);
    positiveErrors = positiveErrors && all(errVals(k,i) > 0);
    lineHandle = plot(k,errVals(k,i),styles{i},'LineWidth',1.5);
    if kStop(i) == 1
      lineHandle.Marker = 'o';
    end
    hold on
  end
  if positiveErrors
    set(gca,'YScale','log');
  end
else
  text(0.5,0.5,'No sweeps completed','HorizontalAlignment','center');
end
xlabel('$k$','Interpreter','latex');
ylabel('Euclidean error norm');
grid on;
title(['Jacobi, Gauss-Seidel, and SOR ',...
       'Iteration Errors'],'Interpreter','latex');
if any(kStop)
  legend(...
    '$\left\|{\bf w}-{\bf w}_{\rm J}^k\right\|$',...
    '$\left\|{\bf w}-{\bf w}_{\rm GS}^k \right\|$',...
    '$\left\|{\bf w}-{\bf w}_{\rm SOR}^k \right\|$',...
    'Interpreter','latex');
end
% Keep the annotations visible even for short runs or zero tolerance.
labels = {'J','GS','SOR'};
info = {['$n = ' num2str(n) '$']};
for i = 1:3
  if isfinite(rate(i))
    info{end+1} = ['$\gamma_{\rm ' labels{i} '} = ' ...
                   num2str(rate(i),'%.6g') '$'];
  end
end
text(0.97,0.64,info,'Units','normalized','HorizontalAlignment','right',...
     'VerticalAlignment','top','Interpreter','latex','FontSize',12);
printstr = strcat('Err_JGSSOR_',num2str(n),'.pdf');
exportgraphics(gca, printstr)

hold off