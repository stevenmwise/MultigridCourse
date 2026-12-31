function u = MGOperator(level,f,DeW,u,hf,MGParam)

rC = MGParam.rC;

% Pre-smoothing
u = smoothQJacDamped(f,DeW,rC,u,hf,MGParam.m1,...
                     MGParam.omega);

% Alternative pre-smoothing options:
% u = smoothRichardson(f,DeW,rC,u,hf,MGParam.m1,...
%                      MGParam.omega);
% u = smoothQGSDamped(f,DeW,rC,u,hf,MGParam.m1,...
%                     MGParam.omega,'fwd');

if level > 0
  hc = 2*hf;
  nfPlusGhost = length(u);
  nf = nfPlusGhost-2;

  % Coarse grid interior dimension is nc.
  nc = nf/2;

  % Compute the residual and restrict to the coarse grid.
  cGr = restriction(getResidual(u,f,DeW,rC,hf));
    
  % Restrict the diffusion coefficients to the coarse
  % grid.
  cDeW = restrictDiff(DeW);
    
  % Approximate on the coarse grid using recursive MG.
  cGc = zeros(nc+2,1);
  for s = 1:MGParam.pCycle
    cGc = MGOperator(level-1,cGr,cDeW,cGc,hc,MGParam);
  end

  % Prolongate the coarse grid correction and update the
  % fine grid approximation.
  u(2:nf+1) = u(2:nf+1)+prolongation(cGc(2:nc+1));
    
  % Post-smoothing.
  u = smoothQJacDamped(f,DeW,rC,u,hf,MGParam.m2,...
                       MGParam.omega);

  % Alternative post-smoothing options:
  % u = smoothRichardson(f,DeW,rC,u,hf,MGParam.m2,...
  %                      MGParam.omega);
  % u = smoothQGSDamped(f,DeW,rC,u,hf,MGParam.m2,...
  %                     MGParam.omega,'bwd');
end

end