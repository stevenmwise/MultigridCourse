%
% poisson1DBPX.m
%
% Calling script for solving the 1D Poisson equation
%
%   -u'' = f
%
% on an interval with homogeneous Dirichlet boundary 
% conditions using Preconditioned Conjugate Gradient 
% (PCG) method with BPX (Bramble-Pasciak-Xu) 
% preconditioner.
%
%% Initialization and Parameters

% Clear command line window and workspace.
clear; clc;

% Tolerance for the true error ||xExact - x||.
tol = 1.0e-09;

% Number of interior points at finest level.
nL = 1023;

% Finest level index. Levels 0 through L give L+1 levels.
L = 9;

% Define the domain of the equation.
xLower = 0.0;
xUpper = 1.0;

% L restrictions must leave at least one coarse interior point.
validateattributes(nL,{'numeric'},{'scalar','integer','positive','finite'});
validateattributes(L,{'numeric'},{'scalar','integer','nonnegative','finite'});
if mod(nL+1,2^L) ~= 0 || (nL+1)/2^L < 2
  error('The fine grid cannot be coarsened L times to a nonempty grid.');
end

% Grid spacing at the finest level.
hL = 1/(nL+1);

% Initialize our approximate solution (e.g. random).
rng(1234);
u0 = rand(nL,1)-0.5;
px = xUpper-xLower;

% Build exact solution and define f accordingly.
x = linspace(xLower+hL,xUpper-hL,nL)';
AL = gallery('tridiag',nL,-1/hL,2/hL,-1/hL);
uExact = exp(sin(3*pi*x/px))-1;
f = AL*uExact;

% MGParam structure.
MGParam.nL   = nL;
MGParam.L    = L;
MGParam.kMax = 100;

% Preconditioner function handle.
precond = @(r) BPXPreconditioner(r,MGParam);

%% Calling the PCG solver

% Solve using PCG with BPX preconditioner.
tic;
[u,iter,errVecFull] = PCG(AL,u0,f,uExact,MGParam.kMax,...
                          tol, precond);
toc;

% errVec(1) is the initial error and iter counts completed PCG updates.
errVec = errVecFull(1:iter+1);
finalErr = errVec(end);
fprintf('Final Euclidean error norm = %g\n',finalErr);
fprintf('PCG stopped after %d updates',iter);
if finalErr > tol
  fprintf(' (tolerance not reached)');
end
fprintf('\n');

%% Plotting

figure(1);
clf;
plot(x,u,'k-','LineWidth',1.5);
xlabel('$x$','Interpreter','latex');
ylabel('$u_L(x)$','Interpreter','latex');
title('Numerical Solution with BPX Preconditioned PCG');
axis([xLower,xUpper,-1.0,2.0]);

figure(2);
clf;
% Include the initial error at k = 0.
plot(0:iter,errVec,'ro','LineWidth',1.5,...
         'DisplayName','$\|{\bf u}_L^{\rm E}-{\bf u}_L^k\|_2$');
if all(errVec > 0)
  set(gca,'YScale','log');
end
xlabel('$k$','Interpreter','latex');
ylabel('Euclidean error norm');
title('PCG-BPX Iteration Error Plot','Interpreter','latex');
hold on;

% Fit the errors after the last four updates, excluding the initial guess.
rate = NaN;
if iter >= 4
  kv = (iter-3):iter;
  last_errors = errVec(kv+1);
  if all(isfinite(last_errors) & last_errors > 0)
    p1 = polyfit(kv',log(last_errors),1);
    rate = exp(p1(1));
    p1k = polyval(p1,0:iter);
    plot(0:iter,exp(p1k),'b','LineWidth',2,...
             'DisplayName','Log-linear fit');
  end
end
legend('show','Interpreter','latex','Location','northeast');

info = {['$L = ' num2str(L) '$'],['$n_L = ' num2str(nL) '$']};
if isfinite(rate)
  fprintf('Computed contraction factor = %.5e\n',rate);
  info = [{['$\gamma_{\rm comp} = ' num2str(rate,'%.6g') '$']},info];
else
  fprintf('No fit available from the last four updates.\n');
end
text(0.03,0.05,info,'Units','normalized','VerticalAlignment','bottom',...
     'FontSize',12,'Interpreter','latex');
printstr = strcat('TrueErr_nL_',...
  num2str(nL),'_L_',num2str(L),'.pdf');
grid on
grid minor
exportgraphics(gca,printstr)
hold off