function u = smoothJacobiDamped(f,u,m,omega)

if ~isnumeric(m) || ~isscalar(m) || ~isreal(m) || ...
    ~isfinite(m) || m < 0 || m ~= fix(m)
  error('The number of smoothing steps must be a nonnegative integer.');
end
if m == 0
  return
end

if ~isnumeric(omega) || ~isscalar(omega) || ~isreal(omega) || ...
    ~(omega > 0 && omega <= 1)
  error('The Jacobi damping parameter must be in (0,1].');
end

nl = length(f);
hl = 1/(nl+1);
if nl == 1
  for j = 1:m
    u = omega*(hl*f/2)+(1-omega)*u;
  end
  return
end
z = zeros(nl,1);

for j = 1:m

  % Compute smoothing step.
  z(1) = (hl*f(1)+u(2))/2.0;
  z(2:nl-1) = (hl*f(2:nl-1)+u(1:nl-2)+u(3:nl))/2.0;
  z(nl) = (hl*f(nl)+u(nl-1))/2.0;

  % Apply damping.
  z(1:nl) = omega*z(1:nl)+(1.0-omega)*u(1:nl);

  u = z;

end

end
