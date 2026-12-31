function z = BPXPreconditioner(r,MGParam)

% Finest level index. Levels 0 through L give L+1 levels.
L = MGParam.L;
validateattributes(L,{'numeric'},{'scalar','integer','nonnegative','finite'});
validateattributes(r,{'numeric'},{'column','nonempty','finite'});
nL = numel(r);
if isfield(MGParam,'nL') && ~isequal(nL,MGParam.nL)
  error('The residual length must match MGParam.nL.');
end
if mod(nL+1,2^L) ~= 0 || (nL+1)/2^L < 2
  error('The fine grid cannot be coarsened L times to a nonempty grid.');
end

% Phase 1: Restriction.
% A cell array accommodates the different residual lengths.
residuals = cell(L+1,1);
residuals{L+1} = r;
for l = L:-1:1
  residuals{l} = restriction(residuals{l+1});
end

% Phase 2: Scaling.
scaled = cell(L+1,1);
for l = 1:(L+1)
  nl = length(residuals{l});
  hl = 1/(nl+1);
  scaled{l} = hl*residuals{l};
end

% Phase 3: Accumulation using Horner-like scheme.
zTemp = scaled{1};
for l = 2:(L+1)
  zTemp = scaled{l}+prolongation(zTemp);
end
z = zTemp;

end