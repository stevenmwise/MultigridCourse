function cgc = coarseGridCorrection(res)

r0 = restriction(res);
n0 = length(r0);
h0 = 1/(n0+1);

% Assemble coarse grid matrix.
A0 = gallery('tridiag',n0,-1.0/h0,2.0/h0,-1.0/h0);

% Solve coarse grid problem and interpolate.
cgc = prolongation(A0\r0);

end
