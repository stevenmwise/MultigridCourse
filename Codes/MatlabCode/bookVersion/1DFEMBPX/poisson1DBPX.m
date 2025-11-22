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

% Number of multigrid levels.
L = 9;

% Define the domain of the equation.
xLower = 0.0;
xUpper = 1.0;

% Grid spacing at finest level.
hL = 1/(nL+1);

% Check that nL+1 is divisible by 2^(L+1) for coarsening.
if mod(nL+1,2^(L+1)) ~= 0
  error('Coarsening error: L is too large.');
end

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

% Trim the error vector to the actual number of 
% iterations.
if iter == 0
  errVec = errVecFull(1);
  iter = 1;
else
  errVec = errVecFull(1:iter);
end

% We can do a quick final L2 error check.
finalErr = errVec(end);
fprintf('Final error in L2 sense = %g\n',finalErr);
fprintf('Code terminated after %d iterations\n',iter);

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
% Plot the true error history up to the stopping
% iteration.
semilogy(1:iter,errVec,'ro','LineWidth',1.5);
xlabel('$k$','Interpreter','latex');
% Corrected title for true error plot.
title('PCG-BPX Iteration Error Plot',...
  'Interpreter','latex');
hold on;

% Calculate convergence rate from last few iterations.
rate = NaN;
rateStr = 'NaN';

% Check if enough iterations were performed for rate 
% calculation.
if iter >= 4

  % Indices for the last 4 iterations performed.
  kv = (iter-3):iter;

  % Corresponding error values.
  last_errors = errVec(kv);

  % Ensure the errors used for log are strictly positive.
  if all(last_errors > 0)
    le = log(last_errors);
    p1 = polyfit(kv',le,1);
    rate = exp(p1(1));
    rateStr = num2str(rate,'%10.5e');

    % Plot the fitted line based on calculated rate.
    p1k = polyval(p1,1:iter);
    semilogy(1:iter,exp(p1k),'b','LineWidth',2)
  end
end

legend(['$\left\|{\bf u}_{\rm exact} - ',...
        '{\bf u}^k\right\|_2$'],...
        'Interpreter','latex');

textYbase = min(errVec(errVec>0));
if isempty(textYbase) || textYbase < tol
  textYbase = tol;
end
textYrate = max(textYbase*100,tol*256);
textYL = textYrate/8;
textYnL = textYrate/32;

% Display the calculated rate.
text(1.5,textYrate,...
  strcat('$\gamma_{\rm comp} =\hspace{.1cm}$',...
  rateStr),'FontSize',14,'Interpreter', 'latex');
text(1.5, textYL, strcat('$L =\hspace{.1cm}$',...
  num2str(L)),'FontSize',14,'Interpreter','latex')
text(1.5, textYnL, strcat('$n_L =\hspace{.1cm}$',...
  num2str(nL)),'FontSize',14,'Interpreter','latex')
printstr = strcat('TrueErr_nL_',...
  num2str(nL),'_L_',num2str(L),'.pdf');
grid on
grid minor
exportgraphics(gca,printstr)
hold off