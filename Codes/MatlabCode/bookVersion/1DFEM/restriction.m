function vRest = restriction(v)

nf = length(v);
if ~isvector(v) || nf < 3 || mod(nf+1,2) ~= 0
  error('Restriction needs an odd number of at least 3 interior nodes.');
end
nc = (nf+1)/2-1;
vRest = zeros(nc,1);

vRest(1:nc) = 0.5*(v(1:2:2*nc-1)+v(3:2:2*nc+1))...
              +v(2:2:2*nc);

end
