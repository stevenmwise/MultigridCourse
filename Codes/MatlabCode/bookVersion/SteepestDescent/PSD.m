function [x,iStop,err] = PSD(A,x0,f,xExact,...
                             maxIterIn,tolIn,Prec)

% iStop counts completed updates. err(k) is the error after update k.
validateattributes(maxIterIn,{'numeric'},{'scalar','integer','nonnegative','finite'});
validateattributes(tolIn,{'numeric'},{'scalar','nonnegative','finite'});
validateattributes(A,{'numeric'},{'square','nonempty','real','finite'});
n = size(A,1);
validateattributes(x0,{'numeric'},{'size',[n 1],'real','finite'});
validateattributes(f,{'numeric'},{'size',[n 1],'real','finite'});
validateattributes(xExact,{'numeric'},{'size',[n 1],'real','finite'});

x = x0;
iStop = 0;
err = zeros(maxIterIn,1);
currentNorm = norm(xExact-x);

for k = 1:maxIterIn
  r = f-A*x;
  if currentNorm <= tolIn || all(r == 0)
    break
  end

  p = Prec(r);
  if ~isequal(size(p),size(r))
    error('The preconditioner must return a column vector the size of r.');
  end
  Ap = A*p;
  num = r'*p;
  denom = p'*Ap;
  if ~isfinite(num) || num <= 0 || ~isfinite(denom) || denom <= 0
    error('PSD breakdown: r''*p and p''*A*p must be finite and positive.');
  end
  lambda = num/denom;
  x = x+lambda*p;

  iStop = k;
  currentNorm = norm(xExact-x);
  err(k) = currentNorm;
end

err = err(1:iStop);

end
