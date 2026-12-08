%Given some coordinates xi in the reference element, return a matrix 
%(nElems, length(xi)) with the corresponding values of the derivatives with   
%respect to x of the solution at the specified elements:
function dudx = dxEvalSolution(usol, mesh, fes, elems, xi)
p            = fes.p;
%Matrix (nxi, p+1) with the values of the derivatives of shape functions:
dphim        = fes.dNCompute(xi); 

%Matrix (nElems,  p+1) with the solution at each element and
%local degree of freedom:
ElemsDof    = fes.ElemsDof(elems, :);
u_ElemsDof  = usol(ElemsDof);
if length(elems)==1 && isrow(ElemsDof)
    u_ElemsDof  = u_ElemsDof.'; %Correct Matlab's behavior in case nElems=1
end

Jm1         = 1./mesh.J(elems)*ones(1,p+1);

%Matrix (nElems,  nxi) with the derivatives with respect to x  
%dudx=dudxi/J of the solution at each element and natural coordinate:
dudx        = Jm1.*u_ElemsDof*dphim.';

end