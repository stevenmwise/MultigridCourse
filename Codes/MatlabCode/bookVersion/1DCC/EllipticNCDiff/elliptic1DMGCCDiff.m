%
%   elliptic1DMGCCDiff.m
%
% Calling script for solving the 1D elliptic equation
%
%   -(D u')' + rC u = f
%
% on an interval, where D is a possibly non-constant,
% everywhere positive diffusion coefficient, and rC is a 
% non-negative constant. The boundary conditions may be 
% taken to be (i) homogeneous Dirichlet,
% (ii) homogeneous Neumann, or (iii) periodic. 
% See the function applyBCs.
% 
% Discretization is accomplished using the cell-centered 
% finite difference method. The cell-centered multigrid
% method is used as the solver.
%
% One can set rC = 0.0, provided that homogeneous 
% Dirichlet boundary conditions are chosen.
%
%% Initialization and Parameters

% Clear command line window and workspace.
clear; clc;

% Tolerance for the scaled norm of the exact error.
tol = 1.0e-11;

% Number of interior cells at finest level.
nL = 1024;

% Finest multigrid level index (levels 0 through L).
L = 10;

% Define the domain of the equation.
xLower = 0.0;
xUpper = 1.0;

validateattributes(nL,{'numeric'},...
  {'scalar','real','finite','integer','positive'},'','nL');
validateattributes(xLower,{'numeric'},...
  {'scalar','real','finite'},'','xLower');
validateattributes(xUpper,{'numeric'},...
  {'scalar','real','finite','>',xLower},'','xUpper');
domainWidth = xUpper-xLower;
hL = domainWidth/nL;

% Parameters for the multigrid solver.
pCycle = 1;
m1     = 3;
m2     = 3;
omega  = 1/2;
kMax   = 100;
rC     = 0.0;

%% Setting up the multigrid solver

% Check that nL is divisible by 2^L.
validateattributes(L,{'numeric'},...
  {'scalar','real','finite','integer','nonnegative'},'','L');
if any(mod(nL,2^L) ~= 0)
  error('nL not divisible by 2^L.  Coarsening error.');
end

MGParam.nL     = nL;
MGParam.xLower = xLower;
MGParam.xUpper = xUpper;
MGParam.L      = L;
MGParam.pCycle = pCycle;
MGParam.m1     = m1;
MGParam.m2     = m2;
MGParam.omega  = omega;
MGParam.kMax   = kMax;
MGParam.tol    = tol;
MGParam.rC     = rC;

% Start from zero and include ghost cells in both solutions.
u      = zeros(nL+2,1);
uExact = zeros(nL+2,1);
f      = zeros(nL  ,1);
xCC    = zeros(nL  ,1);
DeW    = zeros(nL+1,1);

% Build an exact solution and define f accordingly, so we
% can test the true algebraic error.
for i = 1:nL
  x = (i-0.5)*hL+xLower;
  xArg = 3.0*pi*(x-xLower)/domainWidth;
% uExact(i+1) = exp(cos(xArg));
  uExact(i+1) = exp(sin(xArg))-1.0;
  xCC(i) = x;
end

% We next build the finest-grid diffusion array DeW:
for i = 1:nL+1
  xEdge = (i-1.0)*hL+xLower;
  xArg = 2.0*pi*(xEdge-xLower)/domainWidth;

  % Choose one value of D at the east-west edge point:
% DeW(i) = 1.0+0.5*sin(xArg);
  DeW(i) = 1.0;
end

% Apply the BCs to uExact, then compute f by calling 
% FDOperator.
uExact = applyBCs(uExact);
f = FDOperator(uExact,DeW,rC,hL);

%% Call the Multigrid solver.

tic;
[u,errVals,kStop] = multiGridSolver(u,f,DeW,hL,...
                                    MGParam,uExact);
toc;

%% Plotting the numerical solution and error plots.

uPlot(1:nL) = u(2:nL+1);

figure(1)
clf

if nL == 1
  plot(xCC,uPlot,'bo','LineWidth',1.5);
else
  plot(xCC,uPlot,'b-','LineWidth',1.5);
end
title('Numerical Solution u');
xlabel('x');
ylabel('u');

figure(2)
clf
semilogy(1:kStop,errVals(1:kStop,3),'bo','LineWidth',1.5)
hold on
semilogy(1:kStop,errVals(1:kStop,2),'rs','LineWidth',1.5)
semilogy(1:kStop,errVals(1:kStop,1),'kd','LineWidth',1.5)
labels = {...
  '$\left\|{\bf u}_L^{\rm E}-{\bf u}_L^k\right\|_L$',...
  '$\left\|{\bf u}_L^k-{\bf u}_L^{k-1} \right\|_L$',...
  '$\left\|{\bf r}_L^k\right\|_L$'};
info = {['$m_1 = ' num2str(m1) '$'],...
        ['$m_2 = ' num2str(m2) '$'],...
        ['$p = ' num2str(pCycle) '$'],...
        ['$\omega = ' num2str(omega) '$']};

% A log-linear fit needs four positive exact errors.
rate = NaN;
if kStop >= 4 && all(errVals(kStop-3:kStop,3) > 0)
  kv = kStop-3:kStop;
  le = log(errVals(kv,3));
  p1 = polyfit(kv,le,1);
  rate = exp(p1(1));
  p1k = polyval(p1,1:kStop);
  semilogy(1:kStop,exp(p1k),'-k')
  labels{end+1} = 'log-linear fit';
  info = [{['$\gamma_{\rm comp} = $' num2str(rate,'%.5e')]},info];
end

xlabel('$k$','Interpreter','latex');
title('Multigrid Iteration Errors',...
  'Interpreter','latex');
legend(labels,'Interpreter','latex');
text(0.08,0.05,info,'Units','normalized',...
  'VerticalAlignment','bottom','FontSize',14,...
  'Interpreter','latex');
printstr = strcat('Err_nL_',num2str(MGParam.nL(1)),...
  '_m1_',num2str(MGParam.m1),'.pdf');
exportgraphics(gca, printstr)
hold off