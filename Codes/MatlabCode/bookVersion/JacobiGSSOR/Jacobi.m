function [w,errVals,kStop] = Jacobi(f,w,wExact,iterParam)

n = iterParam.n;
h2 = iterParam.h2;
kMax = iterParam.kMax;
tol = iterParam.tol;

validateattributes(n,{'numeric'},{'scalar','integer','positive','finite'});
validateattributes(kMax,{'numeric'},{'scalar','integer','nonnegative','finite'});
validateattributes(tol,{'numeric'},{'scalar','nonnegative','finite'});
validateattributes(h2,{'numeric'},{'scalar','positive','finite'});
validateattributes(f,{'numeric'},{'size',[n 1],'real','finite'});
validateattributes(w,{'numeric'},{'size',[n 1],'real','finite'});
validateattributes(wExact,{'numeric'},{'size',[n 1],'real','finite'});

errVals = zeros(kMax,1);
z = zeros(n,1);

k = 0;
err = norm(wExact-w,2);

% Jacobi loop.
while ((k < kMax) && (err > tol))

  if n == 1
    w(1) = h2*f(1)/2.0;
  else
    z(1) = (h2*f(1)+w(2))/2.0;
    for i = 2:n-1
      z(i) = (h2*f(i)+w(i+1)+w(i-1))/2.0;
    end
    z(n) = (h2*f(n)+w(n-1))/2.0;
    w = z;
  end

  err = norm(wExact-w,2);
  k = k+1;
  errVals(k) = err;

end

kStop = k;

end