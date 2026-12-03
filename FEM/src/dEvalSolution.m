%Given some coordinates xi in the reference element, return a matrix 
%(nElems, length(xi)) with the corresponding values of the derivatives of  
%the solution at the specified elements:
function du = dEvalSolution(usol, fes, elems, xi)

%Matrix (nxi, p+1) with the values of the derivatives of shape functions:
dphim        = fes.dNCompute(xi); 

%Matrix (nElems,  p+1) with the solution at each element and
%local degree of freedom:
ElemsDof    = fes.ElemsDof(elems, :);
u_ElemsDof  = usol(ElemsDof);
if length(elems)==1 && isrow(ElemsDof)
    u_ElemsDof  = u_ElemsDof.'; %Correct Matlab's behavior in case nElems=1
end

%Matrix (nElems,  nxi) with the derivatives of the solution at each element
% and natural coordinate:
du           = u_ElemsDof*dphim.';

end