%Function to compute int(phi_j*phi_l*dphi_i*dx):
function A = ConvectiveTensor_Burguers(fes)

    mesh        = fes.mesh;
    p           = fes.p;
    QuadRule    = fes.QuadRule;

    %Load shape functions in reference element at quadrature nodes:
    %Matrix is of size (nQp, p+1):
    phim        = fes.NCompute(QuadRule.xi);

    %Load derivatives of shape functions in reference element at quadrature nodes:
    %Matrix is of size (nQp, p+1):
    dphim       = fes.dNCompute(QuadRule.xi);
    
    %Loop degrees of freedom with ii,jj,ll. For each (ii,jj,ll) triple, compute
    %the local convective tensor term storaged in vals:
    %   sum_qp w_qp phihat^j(xi_qp) phihat^l(xi_qp) dphihat^i(xi_qp). I, J,
    %   L are the global indices, e.g, I = ElemsDof(K,ii), J =
    %   ElemsDof(K,jj), L = ElemsDof(K,ll)
    
    I           = zeros(mesh.nElems, p+1, p+1, p+1);
    J           = zeros(mesh.nElems, p+1, p+1, p+1);
    L           = zeros(mesh.nElems, p+1, p+1, p+1);
    vals        = zeros(mesh.nElems, p+1, p+1, p+1);
    for ii=1:p+1
        for jj=1:p+1
            for ll=1:p+1

                I(:,ii,jj,ll)       = fes.ElemsDof(:,ii);
                J(:,ii,jj,ll)       = fes.ElemsDof(:,jj);
                L(:,ii,jj,ll)       = fes.ElemsDof(:,ll);
                vals(:,ii,jj,ll)    = ones(mesh.nElems,1)*QuadRule.w'*(phim(:,jj).*phim(:,ll).*dphim(:,ii));

            end
        end
    end

    
    
end