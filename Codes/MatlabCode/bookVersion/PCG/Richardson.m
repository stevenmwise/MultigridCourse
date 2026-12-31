function [x,iStop,err] = Richardson(A,xInitial,f,...
                                    xExact,maxIter,...
                                    tolConvergence,omega)

% iStop counts completed updates. err(k+1) is the error after k updates.
validateattributes(maxIter,{'numeric'},{'scalar','integer','nonnegative','finite'});
validateattributes(tolConvergence,{'numeric'},{'scalar','nonnegative','finite'});
validateattributes(omega,{'numeric'},{'scalar','real','finite'});
validateattributes(A,{'numeric'},{'square','nonempty','real','finite'});
n = size(A,1);
validateattributes(xInitial,{'numeric'},{'size',[n 1],'real','finite'});
validateattributes(f,{'numeric'},{'size',[n 1],'real','finite'});
validateattributes(xExact,{'numeric'},{'size',[n 1],'real','finite'});

x = xInitial;
iStop = 0;
err = zeros(maxIter+1,1);
err(1) = norm(xExact-x);

for k = 1:maxIter
  r = f-A*x;
  if err(k) <= tolConvergence || all(r == 0)
    break
  end
  x = x+omega*r;
  iStop = k;
  err(k+1) = norm(xExact-x);
end

err = err(1:iStop+1);

end
