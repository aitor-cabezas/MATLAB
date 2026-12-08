% Function to generate a fes with p=1 (low-order) and the same nodes than
% those generated at original mesh

function fes = FES_P1_Create(mesh, fes_HO)

%Set type:
fes.type        = 'P1';
p               = fes_HO.p;

%Mesh:
fes.mesh        = mesh;
if mesh.nElems<2
    %         error("There must be more than two elements")
end

%Discretization order for the high-order mesh:
fes.p           = p;
fes.nDof        = fes.mesh.nElems*p+1; % Total degrees of freedom: p+1 + (nElems-1)*p = nElems*p + 1
ElemsDof        = zeros(mesh.nElems, p+1);
for iElem=1:mesh.nElems
    ElemsDof(iElem, :)  = (iElem-1)*p+1:(iElem-1)*p+p+1; % Connectivity matrix
end
fes.ElemsDof    = ElemsDof;

%Chebyshev nodes:
fes.xi          = xi_Chebyshev(1);
fes.NodesCoords = ChebyMesh(fes.mesh.x_faces, p);

%Quadrature rule:
fes.QuadRule    = GaussLegendre(2*1+1);

%The Lagrange polynomials L_j(x) can be written as phi_k(x) a_kj, with
%phi_k(x) the Legendre polynomials. The matrix a_kj can be computed
%from
%   delta_ij = L_j(x_i) = phi_k(x_i) a_kj,
%where x_i are the nodes associated with the Lagrange polynomials.
fes.Lag_Leg     = inv(PolyLegendre(fes.xi, 1));

%Functions to compute shape functions:
fes.NCompute    = @(xi) PolyLag(xi, 1, fes.Lag_Leg);
fes.dNCompute   = @(xi) dPolyLag(xi, 1, fes.Lag_Leg);

end

function Lm = PolyLag(xi, p, Lag_Leg)

Lm      = PolyLegendre(xi, p)*Lag_Leg;

end

function dLm = dPolyLag(xi, p, Lag_Leg)

dLm     = dPolyLegendre(xi, p)*Lag_Leg;

end
