function [soln,eqn,info] = Elliptic(node,elem,bdFlag,pde,option)
%% ELLIPTIC Solve -div(d*grad(u)) + u = f: P1 linear element.
%
%   u = Elliptic(node,elem,bdFlag,pde) produces the linear finite element
%   approximation of the elliptic equation
%
%       - div(d * grad(u)) + u = f   in \Omega,
%
%   with boundary conditions:
%       Dirichlet boundary:    u = g_D on \Gamma_D,
%       Neumann boundary:     d*grad(u)*n = g_N on \Gamma_N,
%       Robin boundary:   g_R*u + d*grad(u)*n = g_N on \Gamma_R.
%
%   The mesh is given by node and elem, and bdFlag marks boundary edges
%   (see meshdoc, bddoc in iFEM). The data structure pde can contain
%   function handles for f, g_D, g_N, g_R, and d. The optional structure
%   'option' determines the solver, multigrid settings, etc.
%
%   Syntax:
%       [soln,eqn,info] = Elliptic(node,elem,bdFlag,pde,option)
%
%   The output structure soln contains:
%       - soln.u:  the nodal solution
%       - soln.Du: the piecewise gradients of the solution
%
%   The output structure eqn contains:
%       - eqn.A:        the modified stiffness matrix, including boundary
%                       conditions and the mass matrix
%       - eqn.b:        the modified load vector
%       - eqn.Lap:      the basic stiffness matrix from the diffusion term
%       - eqn.freeNode: the list of free nodes (not Dirichlet-fixed)
%
%   The output structure info contains:
%       - info.assembleTime: time (sec) to assemble matrices and vector
%       - info.solverTime:   time (sec) to solve the system
%       - info.itStep:       iteration count of mg/amg solver
%       - info.err:          residual norm
%       - info.flag:         solver status
%           0 = converged in fewer than maxIt steps
%           1 = did not converge by maxIt
%           2 = direct solver used
%           3 = no solver called
%
%   Boundary data pde.g_D, pde.g_N, pde.g_R can be scalars/vectors or
%   function handles. Similarly for pde.d (the diffusion coefficient)
%   and pde.f (the right-hand side). Numeric d is per element, f is
%   per element or node, g_D is per fixed node or node, g_N is per
%   Neumann/Robin edge, and g_R is per Robin edge. Scalars are constant.
%   With bdFlag empty, g_D alone means Dirichlet on the whole boundary,
%   g_R means Robin, and otherwise the boundary is Neumann.
%
%   By default:
%       - Direct solver is used for small problems (Ndof <= 2e3).
%       - Multigrid solver is used for larger ones (Ndof > 2e3).
%
%   See also Poisson, mg, amg, gradbasis, findboundary, quadpts.

%% -------------------- PART 0: SETUP --------------------
if nargin < 4
    error('Elliptic:Inputs','Specify node, elem, bdFlag (or []), and pde.');
end
if nargin < 5 || isempty(option), option = struct(); end
if ~isempty(bdFlag)
    validateattributes(bdFlag,{'numeric','logical'},...
                       {'size',size(elem),'integer','>=',0,'<=',3});
end

% Basic sizes
N  = size(node,1);   % number of vertices
NT = size(elem,1);   % number of triangles
Ndof = N;            % P1 element: Ndof = number of vertices

time = cputime;      % record assembling start time

%% -------------------- PART 1: DIFFUSION COEFFICIENT --------------------
if ~isfield(pde,'d'), pde.d = []; end
if ~isfield(option,'dquadorder'), option.dquadorder = 1; end

% K will be the elementwise average of the diffusion coefficient d
% if d is not empty.
K = []; 
if ~isempty(pde.d)
    if ~isa(pde.d,'function_handle')
        % pde.d is a scalar or vector matching the size of elem
        K = checkedData(pde.d,NT,'d');
    else
        % pde.d is a function handle
        [lambda,weight] = quadpts(option.dquadorder);
        nQuad = size(lambda,1);
        K = zeros(NT,1);
        for p = 1:nQuad
            pxy = lambda(p,1)*node(elem(:,1),:)...
                + lambda(p,2)*node(elem(:,2),:)...
                + lambda(p,3)*node(elem(:,3),:);
            K = K + weight(p)*checkedData(pde.d(pxy),NT,'d');
        end
    end
end

%% -------------------- PART 2: GRADIENT BASIS --------------------
% Compute geometric quantities and gradient of local basis
[Dphi,area] = gradbasis(node,elem);
% Dphi(:,1,i) and Dphi(:,2,i) are partial derivatives of the i-th local basis
% function on each element.

%% -------------------- PART 3: ASSEMBLE STIFFNESS (DIFFUSION) MATRIX A ---
A = sparse(Ndof,Ndof);
for i = 1:3
    for j = i:3
        % Stiffness integrand: (d * grad phi_i) . (grad phi_j)
        Aij = (Dphi(:,1,i).*Dphi(:,1,j) + Dphi(:,2,i).*Dphi(:,2,j)).*area;
        if ~isempty(K), Aij = K.*Aij; end
        if (i == j)
            A = A + sparse(elem(:,i),elem(:,j),Aij,Ndof,Ndof);
        else
            A = A + sparse([elem(:,i); elem(:,j)],...
                           [elem(:,j); elem(:,i)],...
                           [Aij; Aij], Ndof, Ndof);
        end
    end
end

%% -------------------- PART 4: ASSEMBLE MASS MATRIX M FOR +u -------------
% The PDE has "+u" term, so we need:
%    M_{ij} = \int_{\Omega} phi_i * phi_j dx.
M = sparse(Ndof,Ndof);

% By default, we can integrate mass terms at order 2 or 3 to be safe
if ~isfield(option,'mquadorder'), option.mquadorder = 2; end
[lambda_m,weight_m] = quadpts(option.mquadorder);
nQuadM = size(lambda_m,1);

for i = 1:3
    for j = i:3
        % M_{ij} on each element
        Mij = zeros(NT,1);
        for p = 1:nQuadM
            % phi_i and phi_j are just barycentric coords for P1
            phi_i_val = lambda_m(p,i);
            phi_j_val = lambda_m(p,j);
            Mij = Mij + weight_m(p) * phi_i_val * phi_j_val;
        end
        Mij = Mij .* area;  % multiply by element area
        if (i == j)
            M = M + sparse(elem(:,i),elem(:,j),Mij,Ndof,Ndof);
        else
            M = M + sparse([elem(:,i); elem(:,j)],...
                           [elem(:,j); elem(:,i)],...
                           [Mij; Mij], Ndof, Ndof);
        end
    end
end

% Combine diffusion + mass
A0 = A;    % keep a copy of the original diffusion matrix
A  = A + M;

%% -------------------- PART 5: ASSEMBLE LOAD VECTOR b --------------------
b = zeros(Ndof,1);
if ~isfield(option,'fquadorder'), option.fquadorder = 3; end

if ~isfield(pde,'f'), pde.f = []; end
if ~isempty(pde.f) && ~isa(pde.f,'function_handle')
    f = checkedData(pde.f,[NT,N],'f');
    if isscalar(f) || numel(f) == NT
        % A constant on each element
        bt = f .* area/3;
        b = accumarray(elem(:), [bt; bt; bt], [Ndof,1]);
    else
        % Integrate the nodal interpolant against the P1 basis exactly.
        values = reshape(f(elem),size(elem));
        bt = (values + sum(values,2)) .* (area/12);
        b = accumarray(elem(:), bt(:), [Ndof,1]);
    end
elseif isa(pde.f,'function_handle')
    % f is a function, integrate with chosen quadrature
    [lambda_f,weight_f] = quadpts(option.fquadorder);
    nQuadF = size(lambda_f,1);
    bt = zeros(NT,3);
    for p = 1:nQuadF
        pxy = lambda_f(p,1)*node(elem(:,1),:)...
            + lambda_f(p,2)*node(elem(:,2),:)...
            + lambda_f(p,3)*node(elem(:,3),:);
        fp = checkedData(pde.f(pxy),NT,'f');
        for i = 1:3
            bt(:,i) = bt(:,i) + weight_f(p)*lambda_f(p,i)*fp;
        end
    end
    bt = bt .* repmat(area,1,3);
    b  = accumarray(elem(:), bt(:), [Ndof,1]);
end

%% -------------------- PART 6: APPLY BOUNDARY CONDITIONS -----------------
[AD,b,u,freeNode] = getbd(A,b);

%% Record assembly time
assembleTime = cputime - time;
if ~isfield(option,'printlevel'), option.printlevel = 1; end
if option.printlevel >= 2
    fprintf('Time to assemble matrix equation = %4.2g s\n',assembleTime);
end

%% -------------------- PART 7: SOLVE THE LINEAR SYSTEM ------------------
% Even when every node is prescribed, return the usual structures.
if isempty(freeNode) && ~(isfield(option,'solver') && strcmp(option.solver,'none'))
    option.solver = 'direct';
elseif ~isfield(option,'solver') || isempty(option.solver)
    if length(u) <= 2e3
        option.solver = 'direct';
    else
        option.solver = 'mg';
    end
end

solver = option.solver;
timeSolve = cputime;

switch solver
    case 'direct'
        if ~isempty(freeNode)
            u(freeNode) = AD(freeNode,freeNode)\b(freeNode);
        end
        residual = norm(b - AD*u);
        info = struct('solverTime',cputime - timeSolve,...
                      'itStep',0,'err',residual,'flag',2,'stopErr',residual);

    case 'none'
        % Just return assembled system, no solution
        info = struct('solverTime',[],'itStep',0,'err',[],'flag',3,'stopErr',[]);

    case 'mg'
        if ~isfield(option,'mgoption'), option.mgoption = []; end
        if ~isfield(option.mgoption,'x0') || isempty(option.mgoption.x0)
            option.mgoption.x0 = u;
        elseif isnumeric(option.mgoption.x0)
            x0 = option.mgoption.x0(:);
            if numel(x0) ~= N && numel(x0) ~= numel(freeNode)
                error('Elliptic:InitialGuess','Wrong number of MG initial values.');
            end
            option.mgoption.x0 = x0;
        end
        if ~isfield(option.mgoption,'solver')
            option.mgoption.solver = 'CG';
        end
        [u,info] = mg(AD,b,elem,option.mgoption);

    case 'amg'
        if ~isfield(option,'amgoption'), option.amgoption = []; end
        % AMG acts only on the free nodes.
        if ~isfield(option.amgoption,'x0') || isempty(option.amgoption.x0)
            option.amgoption.x0 = u(freeNode);
        elseif isnumeric(option.amgoption.x0)
            x0 = option.amgoption.x0(:);
            if numel(x0) == N
                x0 = x0(freeNode);
            elseif numel(x0) ~= numel(freeNode)
                error('Elliptic:InitialGuess','Wrong number of AMG initial values.');
            end
            option.amgoption.x0 = x0;
        end
        if ~isfield(option.amgoption,'solver')
            option.amgoption.solver = 'CG';
        end
        [u(freeNode),info] = amg(AD(freeNode,freeNode), b(freeNode), option.amgoption);

    otherwise
        error('Unknown solver type.');
end

%% -------------------- PART 8: GRADIENT POST-PROCESS ---------------------
% Compute the gradient Du on each element
dudx =  u(elem(:,1)).*Dphi(:,1,1) +...
        u(elem(:,2)).*Dphi(:,1,2) +...
        u(elem(:,3)).*Dphi(:,1,3);
dudy =  u(elem(:,1)).*Dphi(:,2,1) +...
        u(elem(:,2)).*Dphi(:,2,2) +...
        u(elem(:,3)).*Dphi(:,2,3);
Du = [dudx, dudy];

%% -------------------- PART 9: OUTPUT STRUCTURES -------------------------
if nargout == 1
    soln = u;
else
    soln = struct('u',u,'Du',Du);
    eqn  = struct('A',AD,'b',b,'freeNode',freeNode,'Lap',A0);
    info.assembleTime = assembleTime;
    if ~isfield(info,'err')
        info.err = norm(b - AD*u);
    end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%                      S U B F U N C T I O N  getbd
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    function [AD,b,u,freeNode] = getbd(A,b)
    %% Enforce Dirichlet/Neumann/Robin boundary conditions.
    %
    %  This function modifies A and b to incorporate boundary data:
    %    - Dirichlet:   u = g_D on \Gamma_D
    %    - Neumann:     d grad(u)*n = g_N on \Gamma_N
    %    - Robin:       g_R*u + d grad(u)*n = g_N on \Gamma_R
    %
    %  The reaction term +u removes the constant nullspace, including
    %  with pure Neumann data. Neither b nor u needs a mean correction.

    u = zeros(Ndof,1);

    if ~isfield(pde,'g_D'), pde.g_D = []; end
    if ~isfield(pde,'g_N'), pde.g_N = []; end
    if ~isfield(pde,'g_R'), pde.g_R = []; end

    if isempty(bdFlag)
        if ~isempty(pde.g_R)
            bdFlag = setboundary(node,elem,'Robin');
        elseif ~isempty(pde.g_D) && isempty(pde.g_N)
            bdFlag = setboundary(node,elem,'Dirichlet');
        else
            bdFlag = setboundary(node,elem,'Neumann');
        end
    end
    % iFEM returns the edges of BOTH types carrying the g_N term.
    [fixedNode,Neumann,isBdNode] = findboundary(elem,bdFlag);
    freeNode = find(~isBdNode);

    % Handle Robin boundary (bdFlag==3)
    isRobin  = (bdFlag(:) == 3);
    allEdges = [elem(:,[2,3]);
                elem(:,[3,1]);
                elem(:,[1,2])];
    Robin = allEdges(isRobin,:);
    if ~isempty(Robin) && ~isempty(pde.g_R)
        ve = node(Robin(:,1),:) - node(Robin(:,2),:);
        edgeLength = sqrt(sum(ve.^2,2));
        mid        = 0.5*(node(Robin(:,1),:) + node(Robin(:,2),:));
        % Add \int g_R phi_i phi_j ds
        ii = [Robin(:,1); Robin(:,1); Robin(:,2); Robin(:,2)];
        jj = [Robin(:,1); Robin(:,2); Robin(:,1); Robin(:,2)];
        gR = pde.g_R;
        if isa(gR,'function_handle'), gR = gR(mid); end
        temp  = checkedData(gR,size(Robin,1),'g_R').*edgeLength;
        ss    = [temp/3; temp/6; temp/6; temp/3];
        A     = A + sparse(ii,jj,ss,Ndof,Ndof);
    end

    % Add the load on Neumann and Robin edges.
    if ~isempty(Neumann) && ~isempty(pde.g_N)
        if ~isfield(option,'gNquadorder'), option.gNquadorder = 2; end
        [lambdaN,weightN] = quadpts1(option.gNquadorder);
        nQuadN = length(weightN);
        el     = sqrt(sum((node(Neumann(:,1),:) - node(Neumann(:,2),:)).^2,2));
        ge     = zeros(size(Neumann,1),2);
        for q = 1:nQuadN
            xyN  = lambdaN(q,1)*node(Neumann(:,1),:)...
                 + lambdaN(q,2)*node(Neumann(:,2),:);
            gNp = pde.g_N;
            if isa(gNp,'function_handle'), gNp = gNp(xyN); end
            gNp = checkedData(gNp,size(Neumann,1),'g_N');
            for ig = 1:2
                ge(:,ig) = ge(:,ig) + weightN(q)*lambdaN(q,ig)*gNp;
            end
        end
        ge = ge.*repmat(el,1,2);
        b  = b + accumarray(Neumann(:), ge(:), [Ndof,1]);
    end

    % Dirichlet boundary
    if ~isempty(fixedNode)
        if ~isempty(pde.g_D)
            gD = pde.g_D;
            if isa(gD,'function_handle')
                gD = gD(node(fixedNode,:));
            elseif isvector(gD) && numel(gD) == N
                gD = gD(fixedNode);
            end
            u(fixedNode) = checkedData(gD,numel(fixedNode),'g_D');
        end
        % Impose in matrix
        bdidx        = zeros(Ndof,1);
        bdidx(fixedNode) = 1;
        Tbd          = spdiags(bdidx,0,Ndof,Ndof);
        T            = spdiags(1-bdidx,0,Ndof,Ndof);
        AD           = T*A*T + Tbd;
        b            = b - A*u;        % subtract A*u from RHS
        b(fixedNode) = u(fixedNode);   % then set these values
    else
        % pure Neumann or Robin
        AD = A;
    end

    end % getbd
end

function v = checkedData(v,count,name)
% Normalize row vectors before elementwise products to avoid expansion.
validateattributes(v,{'numeric','logical'},{'real','finite','vector'},'Elliptic',name);
if ~isscalar(v) && ~any(numel(v) == count)
    error('Elliptic:DataSize','Wrong number of values for pde.%s.',name);
end
v = double(v(:));
end
