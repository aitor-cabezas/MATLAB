function L2Projection(nElems, p, PlotRes)

    %----------------------------------------------------------------------
    %DATA:
    
    %Function:
    fun         = @(x) sin(5*pi*x);
    
    %Domain limits:
    xLeft       = -1.0;
    xRight      = 1.0;
    
    %----------------------------------------------------------------------
    %GENERATE MESH:
    
    %Create nodes:
    xmesh       = linspace(xLeft, xRight, nElems+1);
    
    %Create mesh and finite element space:
    mesh        = Mesh_Spheric_Create(xmesh);
    fes         = FES_PX_Create(mesh, p);
    
    %----------------------------------------------------------------------
    %SOLVE:
    
    %Mass matrix and right-hand-side (rhs) vector:
    Mm          = MassMatrix_L2Project(fes);
    bv          = ProjectFun_L2(fun, fes);
    
    %Compute unknowns:
    uv          = Mm\bv;
   
    %----------------------------------------------------------------------
    %PLOT RESULTS:
    
    %Define plot nodes and evaluate solution:
    xiplot      = linspace(-1.0, 1.0, 10*p); %plot nodes in [-1,1]
    xplot       = PhysicalCoordinates(mesh, xiplot); %plot nodes in the mesh
    uplot       = EvalSolution(uv, fes, 1:mesh.nElems, xiplot); %solution at the plot nodes
    
    %xplot and uplot contain the values of x and u in matrices of size (nElems x 10p)
    %Construct vectors so that x is sorted from left boundary to right one:
    xplot       = reshape(xplot.', [], 1);
    uplot       = reshape(uplot.', [], 1);
    
    %Plot:
    if PlotRes
        figure()
        plot(xplot, fun(xplot), '-xb')
        hold on
        plot(xplot, uplot, 'r')
        grid on
        legend('u', 'u^h', 'location', 'best')
    end
        
end
