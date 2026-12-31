function vProl = prolongation(v)

if ~isvector(v) || isempty(v)
  error('Prolongation needs a nonempty coarse-grid vector.');
end
nc = length(v);
nf = 2*(nc+1)-1;
vProl = zeros(nf,1);

% Interpolate next to the zero Dirichlet endpoints.
vProl(1) = v(1)/2.0;
vProl(nf) = v(nc)/2.0;

% Linear interpolation at interior points.
vProl(2:2:2*nc) = v(1:nc);
vProl(3:2:2*nc-1) = (v(1:nc-1)+v(2:nc))/2.0;

end
