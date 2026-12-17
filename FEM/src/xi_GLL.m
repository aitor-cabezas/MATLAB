%Return Gauss-Lobatto-Legendre nodes of degree p at the interval [-1,1]:

function xiv = xi_GLL(p)

% Legendre polynomial coefficients
Lnm1      = 1;
Ln        = [1 0];
dLnm1     = 0;
dLn       = 1;

if p==1
    xiv = [-1; 1];
    return
end

%Apply recurrence:
for n=1:p-1
    % Lnp1  = ((2n+1)*x*Ln - n*Ln-1)/n+1
    Lnp1    = ((2*n+1)*conv([1 0],Ln)...
              -n*[zeros(1,length(Ln)-length(Lnm1)+1),Lnm1])/(n+1);
    % dLnp1 = ((2n+1)*(Ln + x*dLn) - n*dLn-1)/n+1
    dLnp1 = ((2*n+1)*(Ln + conv([1 0],dLn))...
            -n*[zeros(1,length(dLn)-length(dLnm1)+1), dLnm1])/(n+1);
    Lnm1    = Ln;
    Ln      = Lnp1;
    dLnm1   = dLn;
    dLn     = dLnp1;
end

% GLL nodes are the roots of dLn

xiv     = sort(roots(dLn));

% Add boundary nodes:
xiv = [-1; xiv; 1];

end