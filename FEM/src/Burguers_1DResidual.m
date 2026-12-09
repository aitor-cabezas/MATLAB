function [F,J] = Burguers_1DResidual(u,CalcJ,model)

mesh        = model.mesh;
fes         = model.fes;
p           = fes.p;
QuadRule    = fes.QuadRule;


%Matrix (nElems,  nQp) with the solution at each element and
%natural coordinate:
uh          = EvalSolution(u,fes,1:mesh.nElems,QuadRule.xi);

%Matrix (nElems,  nQp) with the derivatives of the solution at each element
% and natural coordinate:
duh         = dxEvalSolution(u,mesh,fes,1:mesh.nElems,QuadRule.xi);

% Auxiliary matrices of dimensions (nElems,nQp)
w_qp       = ones(mesh.nElems,1) * QuadRule.w';
wJ_qp      = 1./mesh.J*QuadRule.w';

%Load shape functions in reference element at quadrature nodes:
%Matrix is of size (nQp, p+1):
phim        = fes.NCompute(QuadRule.xi);

%Matrix (nQp, p+1) with the values of the derivatives of shape functions:
dphim        = fes.dNCompute(QuadRule.xi);

%Matrix (nElems,  p+1) that accounts for the integral (-1,1)  
% wm*( 1/2*uh^2(xi_m)-eps/Jk*duhdxi(xi_m))*dphi_idxi(xi_m) 
% at each element and natural coordinate:
IntDomm      = ((ones(mesh.nElems,1) * QuadRule.w') .* 1/2.*uh.^2 ...
                - model.epsu(uh) .* w_qp .* duh) * dphim;

% IntDom vector (1,nDOF) - Global
IntDomv      = accumarray(fes.ElemsDof(:), IntDomm(:), [fes.nDof,1]);

% Boundary term f_R*phi_i(xR)-f_L*phi_i(xL).
uh_R            = EvalSolution(u,fes,[mesh.nElems],1); % xR 
                                                     % position in 1D 
                                                     % belongs to the 
                                                     % last element and 
                                                     % xi=1
duh_R           = dxEvalSolution(u,mesh,fes,[mesh.nElems],1);
h_R             = mesh.x_faces(end) - mesh.x_faces(end-1); 
f_R             = 1/2*model.u_R^2 - model.epsu(uh_R)*duh_R + ...
                  model.C*model.epsu(uh_R)*(uh_R-model.u_R)/h_R;
x_R             = fes.ElemsDof(end,end);
IntDomv(x_R)    = IntDomv(x_R) + f_R;

uh_L            = EvalSolution(u,fes,[1],-1);        % xL 
                                                     % position in 1D 
                                                     % belongs to the 
                                                     % first element and
                                                     % xi=-1
duh_L           = dxEvalSolution(u,mesh,fes,[1],-1);
h_L             = mesh.x_faces(2) - mesh.x_faces(1); 
f_L             = 1/2*model.u_L^2 - model.epsu(uh_L)*duh_L + ...
                  model.C*model.epsu(uh_L)*(model.u_L-uh_L)/h_L;
x_L             = fes.ElemsDof(1,1);
IntDomv(x_L)    = IntDomv(x_L) - f_L;



% Residual 

F       = IntDomv;

% Jacobian matrix computation

if CalcJ

    rows        = zeros(mesh.nElems, p+1, p+1);
    cols        = zeros(mesh.nElems, p+1, p+1);
    vals        = zeros(mesh.nElems, p+1, p+1);

    phi_R       = fes.NCompute(1);
    dphi_R      = fes.dNCompute(1);

    phi_L       = fes.NCompute(-1);
    dphi_L      = fes.dNCompute(-1);
    
    % Auxiliar matrix for the computation of the Jacobian (nElems,nQp)
    wdfdu         = ones(mesh.nElems,1) * QuadRule.w' .* (uh - ...
                  model.depsdu(uh).*duh);

    for ii=1:p+1
        for jj=1:p+1
        rows(:,ii,jj)   = fes.ElemsDof(:,ii);
        cols(:,ii,jj)   = fes.ElemsDof(:,jj);
        % Domain contribution
        vals(:,ii,jj)   = wdfdu*(phim(:,jj).*dphim(:,ii))...
                          - model.epsu(uh).*wJ_qp*(dphim(:,jj).*dphim(:,ii));
        % Right boundary contribution
        vals(end,ii,jj) = vals(end,ii,jj) + ... 
                          phi_R(ii)*(- model.depsdu(uh_R)*phi_R(jj)*duh_R...
                          - model.epsu(uh_R)/mesh.J(end)*dphi_R(jj)...
                          + model.C*model.epsu(uh_R)/h_R*phi_R(jj)...
                          + model.C*model.depsdu(uh_R)/h_R*phi_R(jj)*(uh_R - model.u_R));
        % Left boundary contribution
        vals(1,ii,jj)   = vals(1,ii,jj) + ... 
                        phi_L(ii)*(model.epsu(uh_L)/mesh.J(1)*dphi_L(jj)...
                        + model.depsdu(uh_L)*phi_L(jj)*duh_L...
                        + model.C*model.epsu(uh_L)/h_L*phi_L(jj)...
                        - model.C*model.depsdu(uh_L)/h_L*phi_L(jj)*(model.u_L - uh_L));
                                       
        end
    end

    %Assemble matrix:
    J       = sparse(rows(:), cols(:), vals(:), fes.nDof, fes.nDof);

else 
    J  =    NaN;

end




end