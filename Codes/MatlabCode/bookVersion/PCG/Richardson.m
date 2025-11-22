function [x,iStop,err] = Richardson(A,xInitial,f,...
                                    xExact,maxIter,...
                                    tolConvergence,omega)

% Preallocate error history
% (err(1) for initial guess value).
errorHistory = zeros(maxIter+1,1);
x = xInitial;

% Initial residual norm.
errorHistory(1) = norm(f-A*x);

% Richardson iterations. Loop runs maxIter times.
for k = 2:maxIter+1
  r = f-A*x;
  x = x+omega*r;

  % True error norm.
  currentErrorNorm = norm(xExact-x);
  errorHistory(k) = currentErrorNorm;

  if currentErrorNorm<tolConvergence
    iStop = k;
    err = errorHistory(1:iStop);
    return;

  end
end

% If maxIter iterations are performed without converging.
iStop = maxIter;
err = errorHistory;

end