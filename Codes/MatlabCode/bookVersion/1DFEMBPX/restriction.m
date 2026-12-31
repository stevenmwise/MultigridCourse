function vRest = restriction(v)

% Transpose of linear prolongation, without an extra scaling factor.
validateattributes(v,{'numeric'},{'vector','nonempty'});
nf = length(v);
if nf < 3 || mod(nf,2) == 0
  error('Restriction requires an odd number of at least three fine points.');
end
nc = (nf+1)/2-1;
vRest = zeros(nc,1);

vRest(1:nc) = 0.5*(v(1:2:2*nc-1)+v(3:2:2*nc+1))+v(2:2:2*nc);

end