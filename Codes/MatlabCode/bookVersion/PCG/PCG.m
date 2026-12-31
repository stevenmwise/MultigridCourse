function [x,iStop,err] = PCG(A,xInitial,f,xExact,...
                             maxIter,tolConvergence,Prec)

% iStop counts completed updates. err(k+1) is the error after k updates.
validateattributes(maxIter,{'numeric'},{'scalar','integer','nonnegative','finite'});
validateattributes(tolConvergence,{'numeric'},{'scalar','nonnegative','finite'});
validateattributes(A,{'numeric'},{'square','nonempty','real','finite'});
n = size(A,1);
validateattributes(xInitial,{'numeric'},{'size',[n 1],'real','finite'});
validateattributes(f,{'numeric'},{'size',[n 1],'real','finite'});
validateattributes(xExact,{'numeric'},{'size',[n 1],'real','finite'});

x = xInitial;
r = f-A*x;
iStop = 0;
err = zeros(maxIter+1,1);
err(1) = norm(xExact-x);

for k = 1:maxIter
  if err(k) <= tolConvergence || all(r == 0)
    break
  end

  z = Prec(r);
  if ~isequal(size(z),size(r))
    error('The preconditioner must return a column vector the size of r.');
  end
  num = r'*z;
  if ~isfinite(num) || num <= 0
    error('PCG breakdown: r''*Prec(r) must be finite and positive.');
  end
  if k == 1
    p = z;
  else
    beta = num/numPrev;
    p = z+beta*p;
  end
  Ap = A*p;
  denom = p'*Ap;
  if ~isfinite(denom) || denom <= 0
    error('PCG breakdown: p''*A*p must be finite and positive.');
  end
  alpha = num/denom;
  x = x+alpha*p;
  r = r-alpha*Ap;
  numPrev = num;

  iStop = k;
  err(k+1) = norm(xExact-x);
end

err = err(1:iStop+1);

end
