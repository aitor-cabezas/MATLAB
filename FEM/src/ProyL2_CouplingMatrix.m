%Function to compute the coupling matrix C
% necessary for the computation of L2 projection matrix P = (M_H^-1)C
function C = ProyL2_CouplingMatrix(HO_fes,LOR_fes)

LOR_mesh    = LOR_fes.mesh;
HO_mesh     = HO_fes.mesh;
p           = HO_fes.p;
q           = HO_fes.q;
QuadRule    = LOR_fes.QuadRule;

%Location of quadrature nodes in the physical mesh:
%Matrix is of size (nElems, nQp) (nQp is the number of quadrature nodes):
x_qp        = PhysicalCoordinates(LOR_mesh, QuadRule.xi);

%Evaluate function omega at quadrature points:
omega_qp    = LOR_mesh.omega(x_qp);     %Matrix of size (nElems, nQp)

%Auxiliary matrix of size (nElems, nQp) such that component (iElem,
%iQp) corresponds to the product
%   mesh.J(iElem) * omega_qp(iElem, iQp) * wQuad(iQp):
womegaJ_qp  = (LOR_mesh.J * QuadRule.w') .* omega_qp;

%Load LOR shape functions in reference element at quadrature nodes:
%Matrix is of size (nQp, M):
LOR_phim    = LOR_fes.NCompute(QuadRule.xi);

%Load HO shape functions in reference element at quadrature nodes:
%Matrix is of size (nQp, p+1):
HO_phim     = HO_fes.NCompute(QuadRule.xi);

%Loop degrees of freedom with ii and jj. For each (ii,jj) pair, compute
%the local coupling matrix C:
%   int_K LOR_phi_K^i HO_phi_K^j omega dx = 
%   int_Khat LOR_phihat^i HO_phihat^j omega J_K dxi = 
%   sum_qp LOR_phihat^i(xi_qp) HO_phihat^j(xi_qp) w_qp omega(x_qp) J_K 
rows        = zeros(LOR_mesh.nElems, p+1, 2);
cols        = zeros(LOR_mesh.nElems, p+1, 2);
vals        = zeros(LOR_mesh.nElems, p+1, 2);
for ii=1:p+1
    for jj=1:2

        %For element K, local node "i" corresponds to global node
        %ElemsDof(K,ii)
        rows(:,ii,jj)   = LOR_fes.ElemsDof(:,ii);
        cols(:,ii,jj)   = LOR_fes.ElemsDof(:,jj);

        %Local mass matrix term:
        vals(:,ii,jj)   = womegaJ_qp * (phim(:,ii).*phim(:,jj)) ; %Vector (nElems, 1)

    end
end

%Assemble matrix:
C       = sparse(rows(:), cols(:), vals(:));




end