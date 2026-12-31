%
%   elliptic2DMGCCDiff.m
%
% Calling script for solving the 2D elliptic equation
%
%   -div(D grad(u)) + rC u = f
%
% on a rectangular domain, where D is a possibly 
% non-constant, everywhere positive diffusion 
% coefficient, and rC is a non-negative constant. The 
% boundary conditions may be taken to be 
% (i) homogeneous Dirichlet, (ii) homogeneous Neumann, 
% or (iii) periodic. See the function applyBCs.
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
tol = 1.0e-09;

% Number of interior cells in x,y at finest level.
nL = [1024,1024]; 

% Finest multigrid level index (levels 0 through L).
L = 10;            

% Define the domain of the equation.
xLower = [0.0,0.0];
xUpper = [1.0,1.0];

validateattributes(nL,{'numeric'},...
  {'vector','numel',2,'real','finite','integer','positive'},'','nL');
validateattributes(xLower,{'numeric'},...
  {'vector','numel',2,'real','finite'},'','xLower');
validateattributes(xUpper,{'numeric'},...
  {'vector','numel',2,'real','finite'},'','xUpper');
domainWidth = xUpper(:)-xLower(:);
if any(domainWidth <= 0)
  error('Each upper bound must exceed the lower bound.');
end
hLvec = domainWidth./nL(:);

% Parameters for the multigrid solver.
pCycle = 1;
m1     = 3;
m2     = 3;
omega  = 2/3;
kMax   = 100;
rC     = 2.0;

%% Setting up the multigrid solver

% Check mesh spacing.
if abs(hLvec(1)-hLvec(2)) > 32*eps(max(hLvec))
  error('Grid spacing mismatch in x vs y');
end
hL = hLvec(1);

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
u      = zeros(nL(1)+2,nL(2)+2);
uExact = zeros(nL(1)+2,nL(2)+2);
f      = zeros(nL(1)  ,nL(2)  );
xCC    = zeros(nL(1)  ,nL(2)  );
yCC    = zeros(nL(1)  ,nL(2)  );
DeW    = zeros(nL(1)+1,nL(2)  );
DnS    = zeros(nL(1)  ,nL(2)+1);

% Build an exact solution and define f accordingly, 
% so we can test the true algebraic error.
for i = 1:nL(1)
  x = (i-0.5)*hL+xLower(1);
  xArg = 3.0*pi*(x-xLower(1))/domainWidth(1);
  for j = 1:nL(2)
    y = (j-0.5)*hL+xLower(2);
    yArg = 3.0*pi*(y-xLower(2))/domainWidth(2);
    uExact(i+1,j+1) = exp(cos(xArg)*cos(yArg));
    xCC(i,j) = x;
    yCC(i,j) = y;
  end
end

% We next build the finest-grid diffusion 
% arrays DeW, DnS:
for i = 1:nL(1)+1
  xEdge = (i-1.0)*hL+xLower(1);
  xArg = 2.0*pi*(xEdge-xLower(1))/domainWidth(1);
  for j = 1:nL(2)
    yEdge = (j-0.5)*hL+xLower(2);
    yArg = 2.0*pi*(yEdge-xLower(2))/domainWidth(2);

% Evaluate D at the east-west edge point:
    DeW(i,j) = 1.0+0.5*sin(xArg)*cos(yArg);
  end
end

for i = 1:nL(1)
  xEdge = (i-0.5)*hL+xLower(1);
  xArg = 2.0*pi*(xEdge-xLower(1))/domainWidth(1);
  for j = 1:nL(2)+1
    yEdge = (j-1.0)*hL+xLower(2);
    yArg = 2.0*pi*(yEdge-xLower(2))/domainWidth(2);
    
% Evaluate D at the north-south edge point:
    DnS(i,j) = 1.0+0.5*sin(xArg)*cos(yArg);
  end
end

% Apply the BCs to uExact, then compute f by calling 
% FDOperator.
uExact = applyBCs(uExact);
f = FDOperator(uExact,DeW,DnS,rC,hL);

%% Call the Multigrid solver.

tic;
[u,errVals,kStop] = multiGridSolver(u,f,DeW,DnS,hL,...
                                    MGParam,uExact);
toc;

%% Plotting the numerical solution and error plots.

uPlot(1:nL(1),1:nL(2)) = u(2:nL(1)+1,2:nL(2)+1);

figure(1)
clf

if any(nL == 1)
  % A surface requires at least two cells along each axis.
  scatter(xCC(:),yCC(:),36,uPlot(:),'filled');
else
  surf(xCC,yCC,uPlot,'EdgeColor','none');
end
title('Numerical Solution u');
xlabel('x');
ylabel('y');
zlabel('u(x,y)');
colorbar;
view(2);
axis equal tight;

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
  '_m1_',num2str(MGParam.m1),'_2D.pdf');
exportgraphics(gca, printstr)
hold off