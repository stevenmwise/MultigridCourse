function [u,errVals,kStop] =...
          multiGridSolver(u0,f,DeW,DnS,hf,MGParam,uExact)

nf = size(f);
k = 0;
rC = MGParam.rC;

% Validate controls before allocating the iteration history.
count = {'scalar','real','finite','integer','nonnegative'};
positiveCount = {'scalar','real','finite','integer','positive'};
validateattributes(MGParam.L,{'numeric'},count,'','L');
validateattributes(MGParam.m1,{'numeric'},count,'','m1');
validateattributes(MGParam.m2,{'numeric'},count,'','m2');
validateattributes(MGParam.kMax,{'numeric'},positiveCount,'','kMax');
validateattributes(MGParam.pCycle,{'numeric'},positiveCount,'','pCycle');
pos = {'scalar','real','finite','positive'};
validateattributes(hf,{'numeric'},pos,'','hf');
validateattributes(MGParam.omega,{'numeric'},pos,'','omega');
nonneg = {'scalar','real','finite','nonnegative'};
validateattributes(MGParam.tol,{'numeric'},nonneg,'','tol');
validateattributes(rC,{'numeric'},nonneg,'','rC');

validateattributes(f,{'numeric'},{'2d','nonempty','real','finite'},'','f');
ghostGrid = {'size',nf+2,'real','finite'};
validateattributes(DeW,{'numeric'},...
  {'size',nf+[1,0],'real','finite','positive'},'','DeW');
validateattributes(DnS,{'numeric'},...
  {'size',nf+[0,1],'real','finite','positive'},'','DnS');
validateattributes(u0,{'numeric'},ghostGrid,'','u0');
validateattributes(uExact,{'numeric'},ghostGrid,'','uExact');
if any(mod(nf,2^MGParam.L) ~= 0)
  error('Grid size must be divisible by 2^L.');
end

% If the boundary extension preserves constants, zero
% reaction leaves the solution undetermined up to a constant.
if rC == 0 && all(applyBCs(ones(3,3)) == 1,'all')
  error('Use positive rC for Neumann or periodic boundary conditions.');
end

errorVal = Inf;
errVals = zeros(MGParam.kMax,3);

uo = u0;

while ((k < MGParam.kMax) && (errorVal > MGParam.tol))

  % Apply one multigrid cycle.
  u = MGOperator(MGParam.L,f,DeW,DnS,uo,hf,MGParam);

  % Evaluate various norms.
  residErr =...
            normScaledL2(getResidual(u,f,DeW,DnS,rC,hf));
  correErr = normScaledL2(uo(2:nf(1)+1,2:nf(2)+1)...
                          -u(2:nf(1)+1,2:nf(2)+1));
  exactErr = normScaledL2(uExact(2:nf(1)+1,2:nf(2)+1)...
                          -u(2:nf(1)+1,2:nf(2)+1));

  if ~all(isfinite([residErr,correErr,exactErr]))
    error('Nonfinite error norm at multigrid iteration %d.',k+1);
  end

  k = k+1;
  errVals(k,1) = residErr;
  errVals(k,2) = correErr;
  errVals(k,3) = exactErr;

  fprintf('Multigrid iteration %d:\n', k);
  fprintf('  residual   = %.6e\n', residErr);
  fprintf('  correction = %.6e\n', correErr);
  fprintf('  true error = %.6e\n', exactErr);

  % Stopping criterion (artificial, for demonstration).
  errorVal = exactErr;  
  uo = u;
end

kStop = k;
if errorVal > MGParam.tol
  warning('multiGridSolver:IterationLimit',...
    'Reached kMax = %d with exact error %.6e above tolerance %.6e.',...
    kStop,errorVal,MGParam.tol);
end

end