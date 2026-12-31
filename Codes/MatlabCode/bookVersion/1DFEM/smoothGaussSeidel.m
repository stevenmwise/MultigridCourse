function u = smoothGaussSeidel(f,u,m,sweepDirection)

if ~isnumeric(m) || ~isscalar(m) || ~isreal(m) || ...
    ~isfinite(m) || m < 0 || m ~= fix(m)
  error('The number of smoothing steps must be a nonnegative integer.');
end
if m == 0
  return
end

forward = strcmpi(sweepDirection,'Forward');
if ~forward && ~strcmpi(sweepDirection,'Backward')
  error('Use Forward or Backward for the sweep direction.');
end

nl = length(f);
hl = 1/(nl+1);
if nl == 1
  u = hl*f/2;
  return
end

for sweep = 1:m
  if forward

    % Update first point.
    u(1) = (hl*f(1)+u(2))/2.0;

    % Update interior points.
    for i = 2:nl-1
      u(i) = (hl*f(i)+u(i-1)+u(i+1))/2.0;
    end

    % Update last point.
    u(nl) = (hl*f(nl)+u(nl-1))/2.0;

  else
    
    % Update last point.
    u(nl) = (hl*f(nl)+u(nl-1))/2.0;

    % Update interior points.
    for i = nl-1:-1:2
      u(i) = (hl*f(i)+u(i-1)+u(i+1))/2.0;
    end

    % Update first point.
    u(1) = (hl*f(1)+u(2))/2.0;

  end
end

end
