function [x,iStop,err] = PSD(A,x0,f,xExact,...
                             maxIterIn,tolIn,Prec)

x = x0;

% Pre-allocate error array for maxIterIn iterations.
err = zeros(maxIterIn,1);

for k = 1:maxIterIn
  r = f-A*x;
  p = Prec(r);
  Ap = A*p;
  lambda = (r'*p)/(p'*Ap);

  % Update solution.
  x = x+lambda*p;

  % Error after the k-th iteration.
  currentNorm = norm(xExact-x);
  err(k) = currentNorm; 

  if currentNorm<tolIn
    iStop = k;
    err = err(1:iStop);
    return;

  end
end

% Reached if maxIterIn iterations are completed without 
% meeting tolIn.
iStop = maxIterIn;

end