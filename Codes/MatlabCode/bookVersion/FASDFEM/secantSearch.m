function alphaOpt = secantSearch(uf,ff,hf,s0)

% Tolerance for Secant method
secantTol = 1.0e-06;
% Maximum number of iterations.
maxSecantIter = 5;

% A zero coarse direction leaves the fine iterate unchanged.
if all(s0(:)==0)
  alphaOpt = 0;
  return
end

% Initial guesses for alpha
alpham2 = 0.8;
alpham1 = 0.9;

% Pre-calculate the value of G at the two alpha values.
Gm2 = s0'*restriction(getResidual(...
  uf+alpham2*prolongation(s0),ff,hf));
Gm1 = s0'*restriction(getResidual(...
  uf+alpham1*prolongation(s0),ff,hf));

% Secant iteration loop
for j = 1:maxSecantIter

  % Accept an exact root before forming the secant quotient.
  if Gm1==0
    alphaOpt = alpham1;
    return
  elseif Gm2==0
    alphaOpt = alpham2;
    return
  elseif Gm1==Gm2 || ~isfinite(Gm1) || ~isfinite(Gm2)
    error('secantSearch:Breakdown',...
      'Secant breakdown at iteration %d. Function values must be finite and distinct.',j);
  end

  % Secant update for alpha
  delta = -(alpham1-alpham2)*Gm1/(Gm1-Gm2);
  alphaOpt = alpham1+delta;

  if abs(delta) < secantTol
    break; 
  end

  % Update alpha values for next iteration
  alpham2 = alpham1;
  Gm2 = Gm1;
  alpham1 = alphaOpt;
  Gm1 = s0'*restriction(getResidual(...
    uf+alpham1*prolongation(s0),ff,hf));
end



end