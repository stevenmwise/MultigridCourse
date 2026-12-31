function [u,errVals,kStop] = multiGridSolver(u,f,...
                                             MGParam,...
                                             uExact)

L = MGParam.L;
nL = MGParam.nL;
kMax = MGParam.kMax;
tol = MGParam.tol;
validateattributes(nL,{'numeric'},{'scalar','integer','positive','finite'});
validateattributes(L,{'numeric'},{'scalar','integer','nonnegative','finite'});
n0 = (nL+1)/2^L-1;
if n0 < 1 || n0 ~= fix(n0)
  error('Coarsening must leave a positive integer number of interior nodes.');
end
validateattributes(kMax,{'numeric'},{'scalar','integer','nonnegative','finite'});
validateattributes(tol,{'numeric'},{'scalar','real','nonnegative','finite'});
vector = {'column','numel',nL,'finite'};
validateattributes(u,{'numeric'},vector);
validateattributes(f,{'numeric'},vector);
validateattributes(uExact,{'numeric'},vector);

errVals = zeros(kMax,3);
k = 0;
err = norm(uExact-u,2);

while ((k < kMax) && (err > tol))
  uo = u;
  u = MGOperator(L,f,u,MGParam);

  % Residual, change between iterates, and exact error on level L.
  errVals(k+1,1) = norm(getResidual(f,u),2);
  errVals(k+1,2) = norm(u-uo,2);
  errVals(k+1,3) = norm(uExact-u,2);

  % Stop on the exact error, available for this manufactured problem.
  err = errVals(k+1,3);

  k = k+1;
  
  % Print iteration information.
  fprintf('Multigrid iteration %d:\n',k);
  fprintf('   residual  = %.6e\n',errVals(k,1));
  fprintf('   step norm = %.6e\n',errVals(k,2));
  fprintf('   true error= %.6e\n',errVals(k,3));
end

kStop = k;

end
