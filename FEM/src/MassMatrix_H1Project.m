%Function to compute int(omega*phi_i*phi_j dOmega):
function M = MassMatrix_H1Project(fes)

    mesh        = fes.mesh;
    p           = fes.p;
    QuadRule    = fes.QuadRule;
    
    %Location of quadrature nodes in the physical mesh:
    %Matrix is of size (nElems, nQp) (nQp is the number of quadrature nodes):
    x_qp        = PhysicalCoordinates(mesh, QuadRule.xi);
    
    %Evaluate function omega at quadrature points:
    omega_qp    = mesh.omega(x_qp);     %Matrix of size (nElems, nQp)
    
    %Auxiliary matrix of size (nElems, nQp) such that component (iElem,
    %iQp) corresponds to the product
    %   mesh.J(iElem) * omega_qp(iElem, iQp) * wQuad(iQp):
    womegaJ_qp  = (mesh.J * QuadRule.w') .* omega_qp;

    %Auxiliary matrix of size (nElems, nQp) such that component (iElem,
    %iQp) corresponds to the product
    %   (1/mesh.J(iElem)) * omega_qp(iElem, iQp) * wQuad(iQp):
    womegaJm1_qp  = (1./mesh.J * QuadRule.w') .* omega_qp;

    
    %Load shape functions in reference element at quadrature nodes:
    %Matrix is of size (nQp, p+1):
    phim        = fes.NCompute(QuadRule.xi);

    %Load derivatives of shape functions in reference element at quadrature nodes:
    %Matrix is of size (nQp, p+1):
    dphim       = fes.dNCompute(QuadRule.xi);
    
    %Loop degrees of freedom with ii and jj. For each (ii,jj) pair, compute
    %the local mass matrix term:
    %   int_K phi_K^i phi_K^j omega dx = 
    %   int_Khat phihat^i phihat^j omega J_K dxi = 
    %   sum_qp phihat^i(xi_qp) phihat^j(xi_qp) w_qp omega(x_qp) J_K 
    rows        = zeros(mesh.nElems, p+1, p+1);
    cols        = zeros(mesh.nElems, p+1, p+1);
    vals        = zeros(mesh.nElems, p+1, p+1);
    for ii=1:p+1
        for jj=1:p+1
            
            %For element K, local node "i" corresponds to global node
            %ElemsDof(K,ii)
            rows(:,ii,jj)   = fes.ElemsDof(:,ii);
            cols(:,ii,jj)   = fes.ElemsDof(:,jj);
            
            %Local mass matrix term:
            % vals(:,ii,jj)   = womegaJ_qp * (phim(:,ii).*phim(:,jj)) ; %Vector (nElems, 1)
            vals(:,ii,jj)   = womegaJ_qp * (phim(:,ii).*phim(:,jj)) + womegaJm1_qp * (dphim(:,ii).*dphim(:,jj)) ; %Vector (nElems, 1)
        
        end
    end
    
    %Assemble matrix:
    M       = sparse(rows(:), cols(:), vals(:));
    
end