function residual = getResidual(uf,ff,hf)

% Residual of the nonlinear equation.
residual = ff-NLOperator(uf,hf);        

end