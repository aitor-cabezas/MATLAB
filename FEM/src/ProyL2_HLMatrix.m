%Function to compute L2 projection matrix PHL_k = (Mk_HH^-1)*Mk_HL (local)

function PHL_k  = ProyL2_HLMatrix(HO_fes,M)

    p           = HO_fes.p;
    QuadRule    = HO_fes.QuadRule;
    w           = QuadRule.w;
    hat_xi      = QuadRule.xi;
    
    %Create LOR_mesh and LOR_fes (CL nodes and M LOR subelems) for the HO 
    % reference element
    LOR_nodes   =   ChebyMesh([-1;1], M);
    LOR_mesh    =   Mesh_Cartesian_Create(LOR_nodes);
    LOR_fes     =   FES_PX_Create(LOR_mesh, 1, 'CL');
    
    % Mass matrix Mk_HH computation that accounts for the product
    % int_K phi^HO_i*phi^HO_j*u^HO_j*dx =
    Mk_HH   = zeros(p+1,p+1);
    HO_phim = HO_fes.NCompute(hat_xi);
    
    for ii=1:p+1
        for jj=1:p+1
            Mk_HH(ii,jj)    = w' * ( HO_phim(:,ii) .* HO_phim(:,jj) );
        end
    end
    
    % Mass matrix Mk_HL computation that accounts for the product
    % int_K phi^HO_i*phi^LO_j*u^LO_j*dx =
    
    xim         =   PhysicalCoordinates(LOR_mesh,hat_xi);
    ximt        =   xim';
    xiv         =   ximt(:);
    HO_phim     =   HO_fes.NCompute(xiv);
    LOR_phim    =   LOR_fes.NCompute(hat_xi);
    auxLOR_phim =   repmat(LOR_phim,LOR_mesh.nElems,1);
    wJ_qp       =   kron(LOR_mesh.J,w); %Kronecker product [J1*w, J2*w, ...] 
    Mk_HL       =   zeros(p+1,M+1);
    for ii=1:p+1
        for jj=1:2
            cols            = LOR_fes.ElemsDof(:,jj);
            aux             = wJ_qp.* ( HO_phim(:,ii) .* auxLOR_phim(:,jj) ); 
            vals            = reshape(aux,length(w),LOR_mesh.nElems)' * ones(length(w),1);
            Mk_HL(ii,:)     = Mk_HL(ii,:) + accumarray(cols,vals,[M+1,1])'; 
        end
    end
    
    % L2 projection matrix PHL_k = (Mk_HH^-1)*Mk_HL (local)
    
    PHL_k      = Mk_HH \ Mk_HL;

end