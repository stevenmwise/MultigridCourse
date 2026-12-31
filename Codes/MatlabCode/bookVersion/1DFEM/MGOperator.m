function u = MGOperator(level,f,u,MGParam)

if ~isnumeric(level) || ~isscalar(level) || ~isreal(level) || ...
    ~isfinite(level) || level < 0 || level ~= fix(level)
  error('The multigrid level must be a nonnegative integer.');
end

if isempty(f)
  error('Every grid must have at least one interior node.');
end
nl = length(f);
hl = 1/(nl+1);

if level == 0
    
  % Direct solve at the coarsest level.
  Al = gallery('tridiag',nl,-1.0/hl,2.0/hl,-1.0/hl);
  u = Al\f;
else

  p = MGParam.p;
  if ~isnumeric(p) || ~isscalar(p) || ~isreal(p) || ...
      ~isfinite(p) || p < 1 || p ~= fix(p)
    error('The number of coarse calls p must be a positive integer.');
  end

  % Pre-smoothing.
  u = smoothJacobiDamped(f,u,MGParam.m1,MGParam.omega);

  % Alternative pre-smoothing options:
  % u = smoothGaussSeidel(f,u,MGParam.m1,'Forward');

  % Get residual and restrict to coarse grid.
  cGr = restriction(getResidual(f,u));
  cGc = zeros(size(cGr));

  % Compute the coarse-grid correction with recursive
  % MG call.
  for sig = 1:p
    cGc = MGOperator(level-1,cGr,cGc,MGParam);
  end

  % Correct the solution using coarse-grid correction.
  u = u+prolongation(cGc);

  % Post-smoothing.
  u = smoothJacobiDamped(f,u,MGParam.m2,MGParam.omega);

  % Alternative post-smoothing options:
  % u = smoothGaussSeidel(f,u,MGParam.m2,'Backward');
end

end
