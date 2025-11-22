function operatorResult = NLOperator(uf,hf)

nf = length(uf);

% Zero boundary extension.
uE = [0.0;uf(:);0.0];

for i = 1:nf
  um = uE(i);   
  ui = uE(i+1);   
  up = uE(i+2);
  ui2 = ui*ui;
  ui3 = ui2*ui;
  up2 = up*up;
  up3 = up2*up;
  um2 = um*um;
  um3 = um2*um;

  operatorResult(i) = (-um+2.0*ui-up)/hf...
                      +hf*(0.10*ui3+0.10*ui2*(um+up)...
                      +0.15*ui*(um2+up2)+0.20*(um3+up3));   
end

end