%
% poisson2DMG.m
%
% Calling script for solving the 2D Poisson equation
%
% -\Delta u = f
%
% on a square domain with homogeneous Dirichlet boundary
% conditions using the finite element method 
% (iFEM package) with a multigrid solver.
% Requires iFEM on the MATLAB path and Symbolic Math Toolbox.
%
%% Initialization and Parameter Setting

% Clear command line window and workspace.
clear; clc; close all;

% Tolerance for both iFEM stopping criteria.
tol = 1.0e-09;

% Number of multigrid levels.
L = 5;

validateattributes(tol,{'numeric'},{'real','scalar','finite','positive'});
validateattributes(L,{'numeric'},{'real','scalar','integer','positive'});

% Number of interior nodes per direction after L+1 refinements.
nL = [2^(L+1)-1,2^(L+1)-1];

% Define the domain of the equation.
xLower = [0.0,0.0];
xUpper = [1.0,1.0];

% Define the exact solution and source term.
px = xUpper-xLower;
if any(~isfinite(px)) || px(1) <= 0 || px(1) ~= px(2)
  error('The domain must be a square of positive side length.');
end
syms x y;
uExact = exp(sin(4.0*pi*(x-xLower(1))/px(1))*...
             sin(4.0*pi*(y-xLower(2))/px(2)))-1;
f = -diff(diff(uExact,x),x)-diff(diff(uExact,y),y);

% Convert to MATLAB functions.
fFunc = matlabFunction(f,'Vars',{[x,y]});
uExactFunc = matlabFunction(uExact,'Vars',{[x,y]});

%% Setting up the Mesh and Boundary Conditions

% Initial coarse mesh.
[node,elem] = squaremesh([xLower(1), xUpper(1),...
                          xLower(2), xUpper(2)],...
                         px(1));

% Refine the mesh.
for i = 1:L+1
  [node,elem] = uniformrefine(node,elem);
end

% Set Dirichlet boundary conditions on all boundaries.
bdFlag = setboundary(node,elem,'Dirichlet','all');

%% Setting up the Problem and Solver Parameters

% Problem definition.

% Homogeneous Dirichlet Condition.
pde.g_D = 0;

% Forcing function.
pde.f = fFunc;

% Exact solution for error calculations.
pde.exactu = uExactFunc;

% Multigrid solver parameters.
option.solver                 = 'mg';
option.mgoption.solver        = 'VCYCLE';
option.mgoption.smoothingstep = 3;
option.mgoption.printlevel    = 2;
option.mgoption.tol           = tol;
option.mgoption.solvermaxit   = 100;

%% Calling the iFEM Solver

[soln,eqn,info] = Poisson(node,elem,bdFlag,pde,option);

%% Plotting the Numerical Solution

figure(1)
showresult(node,elem,soln.u);
title('Numerical Solution of the Poisson Equation');
xlabel('x');
ylabel('y');
zlabel('u');
colorbar;

% On dense meshes showresult leaves the mesh panel empty.
meshAxes = subplot(1,3,1);
if isempty(meshAxes.Children)
  triplot(elem,node(:,1),node(:,2));
  axis equal tight
  title('Triangular mesh');
end

%% Error Analysis and Convergence Plots

% Row 1 contains the initial residual in both columns. Subsequent
% rows give an energy error estimate and the relative 2-norm residual.
rate = NaN;
kStop = info.itStep;
errVals = zeros(0,2);
fprintf('Finest mesh: %d by %d interior nodes.\n',nL);
if kStop == 0
  fprintf('No multigrid cycles were performed. No convergence plot.\n');
else
  errVals = info.error;
  k = (0:kStop)';
  fprintf(['iFEM reports the maximum of the relative energy error ',...
           'estimate and the relative 2-norm residual.\n']);
  if ~isfinite(info.stopErr) || info.stopErr > tol
    warning('poisson2DMG:NotConverged','iFEM did not reach tolerance.');
  end

  figure(2)
  clf
  plotVals = errVals;
  plotVals(~isfinite(plotVals) | plotVals <= 0) = NaN;
  semilogy(k(2:end),plotVals(2:end,1),'rs','LineWidth',1.5,...
           'DisplayName','Relative energy error estimate')
  hold on
  semilogy(k,plotVals(:,2),'kd','LineWidth',1.5,...
           'DisplayName','$\|\mathbf{r}_L^k\|_2/\|\mathbf{b}_L\|_2$')

  % Fit the last four relative residuals on a logarithmic scale.
  if kStop >= 4 && all(isfinite(plotVals(end-3:end,2)))
    p1 = polyfit(k(end-3:end),log(errVals(end-3:end,2)),1);
    rate = exp(p1(1));
    semilogy(k,exp(polyval(p1,k)),'-k','DisplayName','log-linear fit')
    text(0.05,0.25,sprintf('$\\gamma_{\\rm comp} = $%.5e',rate),...
         'Units','normalized','FontSize',13,'Interpreter','latex');
    fprintf('Computed residual contraction factor = %.5e\n',rate);
  end

  axis padded
  xticks(0:max(1,ceil(kStop/12)):kStop);
  xlabel('V-cycle number $k$','Interpreter','latex');
  title(sprintf('Multigrid iteration errors (%d by %d interior nodes)',nL));
  legend('Location','northeast','Interpreter','latex');
  text(0.05,0.14,sprintf('$m_1 = m_2 = %d$',option.mgoption.smoothingstep),...
       'Units','normalized','FontSize',13,'Interpreter','latex');
  grid on
  grid minor
  hold off
  drawnow

  % Save the finished plot as a PDF.
  printstr = sprintf('Err_nL_%d_m1_%d.pdf',nL(1),option.mgoption.smoothingstep);
  exportgraphics(gca,printstr)
end

%% L2 Error Computation

L2_error = getL2error(node,elem,pde.exactu,soln.u);
fprintf('\nFinal error in L2 sense = %g\n',L2_error);
