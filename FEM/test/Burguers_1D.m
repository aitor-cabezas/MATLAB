function t2 = Burguers_1D(nElems, p, eps, alpha, C,LOR_Precond, PlotRes)

%Domain limits:
xLeft       = -1.0;
xRight      = 1.0;

%----------------------------------------------------------------------
%GENERATE MESH:

%Create nodes:
xmesh       = linspace(xLeft, xRight, nElems+1);

%Create mesh and finite element space:
mesh        = Mesh_Cartesian_Create(xmesh);
fes         = FES_PX_Create(mesh, p);

%Create LOR mesh and finite element space:
LOR_mesh        = Mesh_Cartesian_Create(fes.NodesCoords);
LOR_fes         = FES_PX_Create(LOR_mesh, 1);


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

t1          = tic();

if LOR_Precond
    model.mesh = LOR_mesh;
    model.fes  = LOR_fes;
    [~,J0]     = Burguers_1DResidual(u0,true,model);
    % spy(J0)
    [L,U,P,Q]  = lu(J0);
    model.mesh = mesh;
    model.fes  = fes;
else
    [~,J0]     = Burguers_1DResidual(u0,true,model);
    % spy(J0)
    [L,U,P,Q]  = lu(J0);
    % [L,U]           = ilu0(J0);
end

display(toc(t1))
t11         = tic();

% Preconditioned residual
function g=gfun(x)
    [f,~]           = Burguers_1DResidual(x,false,model);
    g               = Q*(U\(L\(P*f)));
end


[uv, nIters, flag]   = Anderson1(@gfun, u0, 1e-6, 100, 20);
disp(nIters)

if flag<0
    warning('The method did not converge')
end

t2          = toc(t1);
display(toc(t11))

CheckJacobian(uv,@Burguers_1DResidual,model)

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

