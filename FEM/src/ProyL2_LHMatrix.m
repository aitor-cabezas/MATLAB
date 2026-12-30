%Function to compute L2 projection matrix PLH_k = (Mk_LL^-1)*Mk_LH (local)

function PLH_k  = ProyL2_LHMatrix(HO_fes,M)

p           = HO_fes.p;
QuadRule    = HO_fes.QuadRule;
w           = QuadRule.w;
hat_xi      = QuadRule.xi;

%Create LOR_mesh and LOR_fes (CL nodes and M LOR subelems) for the HO 
% reference element
LOR_nodes   =   ChebyMesh([-1;1], M);
LOR_mesh    =   Mesh_Cartesian_Create(LOR_nodes);
LOR_fes     =   FES_PX_Create(LOR_mesh, 1, 'CL');

% Mass matrix Mk_LL computation that accounts for the product
% int_K phi^LOR_i*phi^LOR_j*u^LOR_j*dx =
Mk_LL       =   zeros(M+1,M+1);
LOR_phim    =   LOR_fes.NCompute(hat_xi);

wJ_qp       =   LOR_mesh.J * w';    % Auxiliar matrix of size (nElems,nQp)

rows        =   zeros(LOR_mesh.nElems,2,2);
cols        =   zeros(LOR_mesh.nElems,2,2);
vals        =   zeros(LOR_mesh.nElems,2,2);

for ii=1:2
    for jj=1:2
        rows(:,ii,jj)   = LOR_fes.ElemsDof(:,ii);
        cols(:,ii,jj)   = LOR_fes.ElemsDof(:,jj);
        vals(:,ii,jj)   = wJ_qp * (LOR_phim(:,ii).*LOR_phim(:,jj));
    end
end

Mk_LL       = sparse(rows(:), cols(:), vals(:), M+1, M+1);

% Mass matrix Mk_LH computation that accounts for the product
% int_K phi^LOR_i*phi^HO_j*u^HO_j*dx =

xim         =   PhysicalCoordinates(LOR_mesh,hat_xi);
ximt        =   xim';
xiv         =   ximt(:);
HO_phim     =   HO_fes.NCompute(xiv);
LOR_phim    =   LOR_fes.NCompute(hat_xi);
auxLOR_phim =   repmat(LOR_phim,LOR_mesh.nElems,1);
wJ_qp       =   kron(LOR_mesh.J,w); %Kronecker product [J1*w, J2*w, ...] 
Mk_LH       =   zeros(M+1,p+1);

for ii=1:2
    for jj=1:p+1
        rows        = LOR_fes.ElemsDof(:,ii);
        aux         = wJ_qp.* ( HO_phim(:,jj) .* auxLOR_phim(:,ii) ); 
        vals        = reshape(aux,length(w),LOR_mesh.nElems)' * ones(length(w),1);
        Mk_LH(:,jj) = Mk_LH(:,jj) + accumarray(rows,vals,[M+1,1]);
    end
end

% L2 projection matrix PHL_k = (Mk_LL^-1)*Mk_LH (local)

PLH_k      = Mk_LL \ Mk_LH;
disp(LOR_nodes)
disp(PLH_k*xi_GLL(8))

end