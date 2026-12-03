function Burguers_1D(nElems, p, eps, C, PlotRes)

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

%----------------------------------------------------------------------
%DATA:

u_L         = 1.0;
u_R         = 0.0;
model.eps   = eps;
model.C     = C;
model.mesh  = mesh;
model.fes   = fes;
model.u_L   = u_L;
model.u_R   = u_R;










end