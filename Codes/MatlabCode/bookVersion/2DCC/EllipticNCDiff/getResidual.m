function residualResult = getResidual(u,f,DeW,DnS,rC,hf)

% Apply the boundary conditions
u = applyBCs(u);

residualResult = f-FDOperator(u,DeW,DnS,rC,hf);

end