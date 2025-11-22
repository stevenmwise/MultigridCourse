function [x,iStop,err] = PCG(A,xInitial,f,xExact,...
                             maxIter,tolConvergence,Prec)

% Preallocate error history
% (err(1) for initial guess error).
errorHistory = zeros(maxIter+1,1);

x = xInitial;
r = f-A*x;
z = Prec(r);
p = z;

% Error of the initial guess.
errorHistory(1) = norm(xExact-x);

% PCG iterations. Loop runs maxIter times.
for k = 2:maxIter+1
  Ap = A*p;
  denom = p'*Ap;
  num = r'*z;
  alpha = num/denom;

  x = x+alpha*p;
  r = r-alpha*Ap; 
  zNew = Prec(r);
  
  denomBeta = num;
  numBeta = zNew'*r;
  beta = numBeta/denomBeta;
  
  p = zNew+beta*p;
  z = zNew;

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