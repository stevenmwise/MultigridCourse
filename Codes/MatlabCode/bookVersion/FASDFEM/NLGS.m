function uf = NLGS(uf,ff,hf)

% Tolerance for Newton's method.
newtonTol = 1e-12;

nf = length(uf);

uE = [0.0;uf(:);0.0];

for i = 2:nf+1
  um = uE(i-1);
  up = uE(i+1);
  ui = uE(i  );
  ui2 = ui*ui;
  ui3 = ui2*ui;
  up2 = up*up;
  up3 = up2*up;
  um2 = um*um;
  um3 = um2*um;

  % Newton iteration for this node.
  for locIt = 1:7
    uiPrev = ui;

    % g(u_i, u_{i-1}, u_{i+1}) - exact coefficients.
    gVal = (0.10*ui3+0.10*ui2*(um+up)...
           +0.15*ui*(um2+up2)+0.20*(um3+up3));

    % Residual F_i(ui).
    FVal = (2.0*ui-um-up)/hf+hf*gVal-ff(i-1);

    dgVal = (0.30*ui2+0.20*ui*(um+up)+0.15*(um2+up2));

    dFVal = 2.0/hf+hf*dgVal;

    delta = -FVal/dFVal;
    ui = ui+delta;

    if abs(delta)<newtonTol
      break
    end
  end

  uE(i) = ui;
end

uf(1:nf) = uE(2:nf+1);

end