function [F,J] = Burguers_1DResidual(u,CalcJ,model)

mesh        = model.mesh;
fes         = model.fes;
QuadRule    = fes.QuadRule;

%Matrix (nElems,  nQp) with the solution at each element and
%natural coordinate:
uh          = EvalSolution(u,fes,1:mesh.nElems,QuadRule.xi);

%Matrix (nElems,  nQp) with the derivatives of the solution at each element
% and natural coordinate:
duh         = dEvalSolution(u,fes,1:mesh.nElems,QuadRule.xi);

% Auxiliary matrix of dimensions (nElems,nQp) (1/Jk)*w
wJ_qp       = (1./mesh.J) * QuadRule.w';

%Load shape functions in reference element at quadrature nodes:
%Matrix is of size (nQp, p+1):
phim        = fes.NCompute(QuadRule.xi);

%Matrix (nQp, p+1) with the values of the derivatives of shape functions:
dphim        = fes.dNCompute(QuadRule.xi);

%Matrix (nElems,  p+1) that accounts for the integral (-1,1)  
% wm*( 1/2*uh^2(xi_m)-eps/Jk*duhdxi(xi_m))*dphi_idxi(xi_m) 
% at each element and natural coordinate:
IntDomm      = ((ones(mesh.nElems,1) * QuadRule.w') .* 1/2*uh.^2 ...
                - model.eps * wJ_qp .* duh) * dphim;

% IntDom vector (1,nDOF) - Global
IntDomv                     = zeros(fes.nDof,1);
IntDomv(fes.ElemsDof(:))    = IntDomm(:);

% Boundary term f_R*phi_i(xR)-f_L*phi_i(xL).
uh_R            = uh(nElems,:)*phim(:,p+1); % xR position in 1D belongs to the 
                                    % last element and local position p+1
duh_R           = duh(nElems,:)*phim(:,p+1);
h_R             = mesh.x_faces(mesh.nElems) - mesh.x_faces(mesh.nElems-1); 
f_R             = 1/2*model.u_R^2 - model.eps*duh_R + model.C*model.eps*(uh_R-u_R)/h_R;
x_R             = FesElemsDof(mesh.nElems,p+1);
IntDomv(x_R)    = IntDomv(x_R) + f_R;

uh_L            = uh(1,:)*phim(:,1); % xL position in 1D belongs to the 
                             % first element and local position 1
duh_L           = duh(1,:)*phim(:,1);
h_L             = mesh.x_faces(2) - mesh.x_faces(1); 
f_L             = 1/2*model.u_L^2 - model.eps*duh_L + model.C*model.eps*(u_L-uh_L)/h_L;
x_L             = FesElemsDof(1,1);
IntDomv(x_L)    = IntDomv(x_L) - f_R;



% Residual 

F       = IntDomv;

% Jacobian matrix computation

if CalcJ


end




end