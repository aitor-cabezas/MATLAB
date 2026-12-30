function t2 = Burguers_1D(nElems, p, eps, alpha, C,LOR_Precond, PlotRes,...
                          fact_type, M)

%Domain limits:
xLeft       = -1.0;
xRight      = 1.0;

%----------------------------------------------------------------------
%GENERATE MESH:

%Create nodes:
xmesh       = linspace(xLeft, xRight, nElems+1); % Uniform mesh
% xmesh       = zeros(nElems+1,1);                   % Non-uniform mesh
% N           = length(xmesh);
% for i=0:N-1
% 
%     xmesh(i+1)    = sin(pi*i/(2*(N-1)));
% 
% end

% %Create mesh and finite element space:
% mesh        = Mesh_Cartesian_Create(xmesh);
% fes         = FES_PX_Create(mesh, p);
% 
% %Create LOR mesh and finite element space:
% LOR_mesh        = Mesh_Cartesian_Create(fes.NodesCoords);
% LOR_fes         = FES_PX_Create(LOR_mesh, 1);

%Create HO_mesh and HO_fes (GLL nodes)
HO_mesh     = Mesh_Cartesian_Create(xmesh);
HO_fes      = FES_PX_Create(HO_mesh, p, 'GLL');

%Create LOR_mesh and LOR_fes (CL nodes and M LOR subelems per HO element)
% for the HO mesh 
LOR_nodes   =   ChebyMesh(HO_mesh.x_faces, M);
LOR_mesh    =   Mesh_Cartesian_Create(LOR_nodes);
LOR_fes     =   FES_PX_Create(LOR_mesh, 1, 'CL');

%Local projection matrix
Pk          = ProyL2_LHMatrix(HO_fes,M);


%----------------------------------------------------------------------
%DATA:
u_L             = 1.0;
u_R             = 0.0;

% Nonlinear diffusion % eps(u)= eps*(1+alpha*u^2)
model.epsu      = @(u) eps*(1+alpha*u.^2);
model.depsdu    = @(u) 2*eps*alpha*u;
model.eps       = eps;
model.alpha     = alpha;
model.C         = C;
model.mesh      = mesh;
model.fes       = fes;

% Boundary Conditions
model.u_L   = u_L;
model.u_R   = u_R;

% Initial guess
u0          = ones(fes.nDof,1);

% Solution of the nonlinear equation
if LOR_Precond
    model.mesh = LOR_mesh;
    model.fes  = LOR_fes;
    tJ         = tic();
    [~,J0]     = Burguers_1DResidual(u0,true,model);
    tCalcJ     = toc(tJ);
    fprintf('Time for the Jacobian computation: %f s\n',tCalcJ)

    % spy(J0)
    switch fact_type
        case 'LU_total'
            tfact     = tic();
            [L,U,P,Q] = lu(J0);
            tLU_total = toc(tfact);
            fprintf('Time for the LU_total computation: %f s\n',tLU_total)
        case 'ILU0'
            tfact      = tic();
            % a          = 2:p; % Local indices withing each block
            % b          = 0:p:(nElems-1)*p; % Offsets applied to each block
            % M          = a' + b; % Matrix for the nodes indices 
            %                      % withing each block
            % IntIndv    = reshape(M,1,[]); % Internal node index vector 
            %                               % concatenating elements
            % ExtIndv    = 1:p:nElems*p+1;  % Indices for the nodes that splits
            %                            % elements
            % pp         = [IntIndv,ExtIndv]; %Permutation vector
            % Jpp        = J0(pp,pp);         %Permutated Jacobian matrix 
            setup.type ='nofill';
            [L,U]      = ilu(J0,setup);
            tILU0      = toc(tfact);
            pp         = 1:nElems*p+1;
            fprintf('Time for the ILU0 computation: %f s\n',tILU0)

        otherwise

            error('Incorrect factorization name.');

    end
    model.mesh = mesh;
    model.fes  = fes;
else
    tJ         = tic();
    [~,J0]     = Burguers_1DResidual(u0,true,model);
    tCalcJ     = toc(tJ);
    fprintf('Time for the Jacobian computation: %f s\n',tCalcJ)
    % spy(J0)
    switch fact_type
        case 'LU_total'
        tfact     = tic();
        [L,U,P,Q] = lu(J0);
        tLU_total = toc(tfact);
        fprintf('Time for the LU_total computation: %f s\n',tLU_total)
        case 'ILU0'
        tfact      = tic();
        a          = 2:p; % Local indices withing each block
        b          = 0:p:(nElems-1)*p; % Offsets applied to each block
        M          = a' + b; % Matrix for the nodes indices withing 
                             % each block
        IntIndv    = reshape(M,1,[]); % Internal node index vector 
                                   % concatenating elements
        ExtIndv    = 1:p:nElems*p+1;  % Indices for the nodes that splits
                                   % elements
        pp         = [IntIndv,ExtIndv]; %Permutation vector
        Jpp        = J0(pp,pp);         %Permutated Jacobian matrix               
        setup.type ='nofill';
        [L,U]      = ilu(Jpp,setup);
        tILU0      = toc(tfact);
        fprintf('Time for the ILU0 computation: %f s\n',tILU0)

        otherwise

        error('Incorrect factorization name.');

    end
end

% Preconditioned residual
function g=gfun(x)
    [f,~]           = Burguers_1DResidual(x,false,model);
    switch fact_type
        case 'LU_total'
        g               = Q*(U\(L\(P*f)));
        case'ILU0'
        g               = zeros(size(f));
        g(pp)           = U\(L\f(pp));
    end
end

tSolve  = tic();
[uv, nIters, flag]   = Anderson1(@gfun, u0, 1e-6, 100, 20);
tNLS    = toc(tSolve);
fprintf('Time for the NLS: %f s\n',tNLS)
fprintf('Number of iterations: %d \n',nIters)

if flag<0
    warning('The method did not converge')
end


% CheckJacobian(uv,@Burguers_1DResidual,model)

%----------------------------------------------------------------------
%PLOT RESULTS:

%Define plot nodes and evaluate solution:
xiplot      = linspace(-1.0, 1.0, 10*p); %plot nodes in [-1,1]
xplot       = PhysicalCoordinates(mesh, xiplot); %plot nodes in the mesh
uplot       = EvalSolution(uv, fes, 1:mesh.nElems, xiplot); %solution at the plot nodes

%xplot and uplot contain the values of x and u in matrices of size (nElems x 10p)
%Construct vectors so that x is sorted from left boundary to right one:
xplot       = reshape(xplot.', [], 1);
uplot       = reshape(uplot.', [], 1);

%Plot:
if PlotRes
    figure()
    plot(xplot, uplot, 'r')
    legend('u^h', 'location', 'best')
end



end

