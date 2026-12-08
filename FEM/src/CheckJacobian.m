function CheckJacobian(u,fun,model) 

    nDof    = length(u);
    h       = 1e-4;
    
    % Perturbed solution: Jacobian approximation using central 
    % differences J(:,j) = (F(u+h)-F(u-h))/2h
    Japprox = zeros(nDof,nDof);
    for j=1:nDof
        ej           = zeros(nDof,1);
        ej(j)        = 1.0;
        up           = u + h*ej;
        Fp           = fun(up,false,model);
        um           = u - h*ej;
        Fm           = fun(um,false,model);
        Japprox(:,j) = (Fp-Fm)/(2*h);
    
    end
    
    [~,J]   = fun(u,true,model);
    ErrorAbs = norm(J-Japprox,'fro');
    fprintf('Jacobian absolute error: %e\n',ErrorAbs);
    ErrorRel = norm(J-Japprox,'fro')/norm(Japprox,'fro');
    fprintf('Jacobian relative error: %e\n',ErrorRel);

    % Error matrix
    E = full(J - Japprox);
    figure
    imagesc(abs(E))
    colorbar
    xlabel('Column j')
    ylabel('Row i')
    title('Absolute error in the Jacobian')
    axis equal tight

end