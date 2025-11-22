function [uf,errVals,kStop] = FASDSolver(uf,ff,...
                                         hf,uExactf,...
                                         maxIter,tol)

nf = length(uf);

nc = (nf+1)/2-1;
hc = 1.0/(nc+1);

errVals = zeros(maxIter,2);

for kIter = 1:maxIter

  % SSO sweep on the fine grid.
  uf = NLGS(uf,ff,hf);

  % Fine grid residual after smoothing.
  rf = getResidual(uf,ff,hf);

  % Manufacture the coarse grid -Laplacian matrix.
  onesCoarse = ones(nc,1);
  Ac = spdiags([-onesCoarse,2*onesCoarse,-onesCoarse],...
               -1:1,nc,nc);
  Ac = Ac/hc;
      
  % Solve for coarse grid correction direction.
  s0 = Ac\restriction(rf);

  % Secant line search for optimal step size.
  alphaOpt = secantSearch(uf,ff,hf,s0);
      
  % Compute coarse correction.
  cGc = alphaOpt*prolongation(s0);
      
  % Update fine grid solution.
  uf = uf+cGc;

  % Convergence bookkeeping.
  errVals(kIter,1) = norm(uf-uExactf,2);
  errVals(kIter,2) = norm(getResidual(uf,ff,hf),2);
  errVals(kIter,3) = norm(cGc,2);

  fprintf(['Iter %3d: residual = %.3e, ',...
    'true error = %.3e, alpha0 = %.4f\n'],...
    kIter, errVals(kIter,2),errVals(kIter,1), alphaOpt);

  if errVals(kIter,1)<tol
    fprintf('Converged after %d iterations.\n',kIter);
    kStop = kIter;
    return
  end
end

fprintf(['Solver did not converge within %d ',...
         'iterations.\n'],maxIter);
kStop = kIter;

end