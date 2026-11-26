 function err_Lq = errLq(u_h, fes, u, q)

    if q < 1
        warning('q has to be greater or equal to 1.0')
        return
    end

    mesh        = fes.mesh;
    QuadRule    = fes.QuadRule;
    elems       = 1:mesh.nElems;

    %Location of quadrature nodes in the physical mesh:
    %Matrix is of size (nElems, nQp) (nQp is the number of quadrature nodes):
    x_qp        = PhysicalCoordinates(mesh, QuadRule.xi);

    %Evaluate function omega at quadrature points:
    omega_qp    = mesh.omega(x_qp);     %Matrix of size (nElems, nQp)

    %Auxiliary matrix of size (nElems, nQp) such that component (iElem,
    %iQp) corresponds to the product
    %   mesh.J(iElem) * omega_qp(iElem, iQp) * wQuad(iQp):
    womegaJ_qp  = (mesh.J * QuadRule.w') .* omega_qp;
    
    %Given some coordinates xi in the reference element, return a matrix 
    %(nElems, length(xi)) with the corresponding values of the solution 
    % at the specified elements:
    uh_local    = EvalSolution(u_h, fes, elems, QuadRule.xi);

    %Evaluate function at quadrature points:
    uanal_qp    = u(x_qp);      %Matrix of size (nElems, nQp)

    err_m       = abs(uanal_qp-uh_local).^q; %Auxiliary matrix |u-uh|^q
                                                 % of size (nElems, nQp)

    errLq_m     = err_m.*womegaJ_qp; %Matrix of size (nElems, nQp)
                                        

    errLq_v     = sum(errLq_m,2);    %Vector of size (nElems, 1). %Each
                                         % row corresponds to 
                                         % int_E|u-uh|^q

    err_Lq      = sum(errLq_v)^(1/q);  % Lq error for the whole domain.

end