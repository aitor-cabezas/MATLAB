%Function to compute int(f * phi_i dOmega)
function b=ProjectFun_H1(fun,dfun,fes)

mesh        = fes.mesh;
p           = fes.p;
QuadRule    = fes.QuadRule;

%Location of quadrature nodes in the physical mesh:
%Matrix is of size (nElems, nQp) (nQp is the number of quadrature nodes):
x_qp        = PhysicalCoordinates(mesh, QuadRule.xi);
omega_qp    = mesh.omega(x_qp);

%Evaluate function at quadrature points:
f_qp        = fun(x_qp);      %Matrix of size (nElems, nQp)

%Evaluate function derivative at quadrature points:
df_qp       = dfun(x_qp);      %Matrix of size (nElems, nQp)

%Auxiliary matrix of size (nElems, nQp) such that component (iElem,
%iQp) corresponds to the product
%   mesh.J(iElem) * omega_qp(iElem, iQp) * wQuad(iQp):
womegaJ_qp  = (mesh.J * QuadRule.w') .* omega_qp;

%Auxiliary matrix of size (nElems, nQp)
womega_qp = (ones(mesh.nElems,1) * QuadRule.w') .* omega_qp;

%Load shape functions in reference element at quadrature nodes:
%Matrix is of size (nQp, p+1):
phim        = fes.NCompute(QuadRule.xi);

%Load derivatives of shape functions in reference element at quadrature nodes:
%Matrix is of size (nQp, p+1):
dphim       = fes.dNCompute(QuadRule.xi);

%Construct matrix (nElems, p+1) with the local terms of b. 
%Note that the sizes of the matrices are
%   (nElems, p+1) = (nElems, nQp) x (nQp, p+1)
%and that, by multiplying the matrices, we are performing the summation
%over the quadrature nodes:
b_ElemsDof  = (f_qp .* womegaJ_qp) * phim + (df_qp .* womega_qp) * dphim ;

%Assembly terms onto global vector:
b           = zeros(fes.nDof, 1);
for ii=1:p+1
    global_dofs     = fes.ElemsDof(:,ii);
    b(global_dofs)  = b(global_dofs) + b_ElemsDof(:,ii);
end
%Alternatively (this option is slightly better):
%     b           = fes.AsblyMat * b_ElemsDof(:);

end