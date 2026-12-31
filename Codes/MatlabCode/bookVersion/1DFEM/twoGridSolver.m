function [u,errVals,kStop] = twoGridSolver(u,f,n1,m1,...
                                           omega,kMax,...
                                           tol,uExact)

validateattributes(n1,{'numeric'},{'scalar','integer','finite'});
if n1 < 3 || mod(n1+1,2) ~= 0
  error('The fine grid needs an odd number of at least 3 interior nodes.');
end
validateattributes(kMax,{'numeric'},{'scalar','integer','nonnegative','finite'});
validateattributes(tol,{'numeric'},{'scalar','real','nonnegative','finite'});
vector = {'column','numel',n1,'finite'};
validateattributes(u,{'numeric'},vector);
validateattributes(f,{'numeric'},vector);
validateattributes(uExact,{'numeric'},vector);

errVals = zeros(kMax,3);
k = 0;
err = norm(uExact-u,2);

while ((k < kMax) && (err > tol))
    
  % Pre-smoothing (using damped Jacobi by default).
  u = smoothJacobiDamped(f,u,m1,omega);

  % Alternative pre-smoothing options:
  % u = smoothGaussSeidel(f,u,m1,'Forward');

  % Compute and apply coarse grid correction.
  res = getResidual(f,u);
  cgc = coarseGridCorrection(res);
  u = u+cgc;

  % Level-1 norms of the residual before correction, the prolonged
  % correction, and the exact error after correction.
  errVals(k+1,1) = norm(res,2);
  errVals(k+1,2) = norm(cgc,2);
  errVals(k+1,3) = norm(uExact-u,2);
  
  % Stop on the exact error, available for this manufactured problem.
  err = errVals(k+1,3);

  k = k+1;
  
  % Print iteration information.
  fprintf('Two-grid iteration %d:\n',k);
  fprintf('   residual before correction = %.6e\n',errVals(k,1));
  fprintf('   correction= %.6e\n',errVals(k,2));
  fprintf('   true error= %.6e\n',errVals(k,3));
end

kStop = k;

end
