function GeometricProgressionGrid(hmin::Float64, hmax::Float64, nElems::Int)

    #Compute elems_ratio:
    elems_ratio         = (hmax/hmin)^(1/(nElems-1))
    hv                  = zeros(nElems)
    sv                  = zeros(nElems+1)
    hv[1]               = hmin
    sv[2]               = hmin
    for ii=2:nElems
        hv[ii]          = hv[ii-1]*elems_ratio
        sv[ii+1]        = sv[ii]+hv[ii]
    end

    return hv, sv, elems_ratio
    
end

function GenerateNodes(xL::Float64, xR::Float64, hfun::Function; Deltax::Float64=1e-3)

    #Compute int(0,x, dx'/hmesh(x')) with midpoint rule:
    nInterp         = Int(ceil((xR-xL)/Deltax))
    Iv_interp       = zeros(nInterp)
    xv_interp       = linspace(xL, xR, nInterp)
    for ii=1:nInterp-1
        x_ii                = 0.5*(xv_interp[ii+1]+xv_interp[ii])
        h_ii               = hfun([x_ii])[1]
        Iv_interp[ii+1]     = Iv_interp[ii] + (xv_interp[ii+1]-xv_interp[ii])/h_ii
    end
    
    #Correct sizes so that last element lies in right boundary. I.e., multiply mesh sizes
    #by factor alpha<1 such that
    #   N   = ceil(I(L))
    #   int(0,L,dx/(alpha h))= N
    #Then, I_new = I / alpha = I * N/I(L)
    nElems          = Int(ceil(Iv_interp[nInterp]))
    Iv_interp       .*= nElems / Iv_interp[nInterp]   #linear correction factor

    #Compute mesh nodes:
    xv_mesh         = zeros(nElems+1)
    xv_mesh[1]      = xL
    iElem           = 1
    ElemGuess       = 1
    #Find where iElem ends:
    while iElem<nElems
    
        if iElem <= Iv_interp[ElemGuess+1]
        
            #New element iElem ends inside old element ElemGuess.
            xv_mesh[iElem+1]    = xv_interp[ElemGuess] + 
                                    (xv_interp[ElemGuess+1]-xv_interp[ElemGuess])/
                                    (Iv_interp[ElemGuess+1]-Iv_interp[ElemGuess])*
                                    (iElem-Iv_interp[ElemGuess])
                                    
            #Search new element:
            iElem               += 1
            
        else
        
            #Search in next old element:
            ElemGuess           += 1
            
        end 
            
    end 
    xv_mesh[nElems+1]   = xR
    
#     figure()
#     plot(diff(Iv_interp))
#     error("")
#     plot(xv_interp, Iv_interp, "b")
#     plot(xv_mesh, Vector(0:nElems), "xr")
#     error("")
    
    return xv_mesh, nElems 
    
end 

#=
function Tr12Mesh_CreateFromGrid(xv::Vector{Float64}, yv::Vector{Float64}; 
    MeshOrder::Int=1)

    #Check inputs:
    if length(yv)!=2
        error("length of yv must be 2")
    end 
    
    #Allocate outputs:
    nBoundaries             = 4
    mesh                    = TrMesh()
    boundary_meshes         = Vector{TrBmesh}(undef, nBoundaries)
    
    #Set up some fields:
    mesh.dim                = 2
    mesh.VertsPerElem       = 3
    mesh.NodesPerElem       = (MeshOrder+1)*(MeshOrder+2)÷2
    mesh.order              = MeshOrder
    mesh.nBounds            = nBoundaries
    mesh.bmesh              = boundary_meshes
    for ii=1:nBoundaries
        boundary_meshes[ii]                 = TrBmesh()
        boundary_meshes[ii].dim             = 2
        boundary_meshes[ii].VertsPerElem    = 2
        boundary_meshes[ii].NodesPerElem    = MeshOrder+1
        boundary_meshes[ii].order           = MeshOrder
        boundary_meshes[ii].nVerts          = 0
        boundary_meshes[ii].nNodes          = 0
        boundary_meshes[ii].nElems          = 0
        boundary_meshes[ii].ElemsNodes      = zeros(0,2)
    end

    #--------------------------------------------------------------
    #CREATE LINEAR MESH:

    #Mesh nodes:
    Nx                  = length(xv)
    Ny                  = length(yv)
    xm,ym               = ndgrid(xv,yv)
    mesh.NodesCoords    = [xm[:] ym[:]]
    mesh.nVerts         = Nx*Ny
    mesh.nNodes         = Nx*Ny

    #Inner elements:
    mesh.nElems         = 2*(Nx-1)*(Ny-1)
    mesh.ElemsNodes     = zeros(Int,mesh.nElems,3)
    iElem               = 1
    for jj=1:Ny-1, ii=1:Nx-1
        mesh.ElemsNodes[iElem,1]    = ii+jj*Nx
        mesh.ElemsNodes[iElem,2]    = ii+(jj-1)*Nx
        mesh.ElemsNodes[iElem,3]    = ii+1+(jj-1)*Nx
        mesh.ElemsNodes[iElem+1,1]  = ii+1+(jj-1)*Nx
        mesh.ElemsNodes[iElem+1,2]  = ii+1+jj*Nx
        mesh.ElemsNodes[iElem+1,3]  = ii+jj*Nx
        iElem                       += 2
    end

    #Boundaries:
    boundary_meshes[1].nElems           = Nx-1
    boundary_meshes[3].nElems           = Nx-1
    boundary_meshes[1].ElemsNodes       = zeros(Nx-1,2)
    boundary_meshes[3].ElemsNodes       = zeros(Nx-1,2)
    for ii=1:Nx-1, jj=1:2, 
        boundary_meshes[1].ElemsNodes[ii,jj]    = ii+jj-1
        boundary_meshes[3].ElemsNodes[ii,jj]    = (Nx-ii-jj+2) + (Ny-1)*Nx
    end
    boundary_meshes[2].nElems           = Ny-1
    boundary_meshes[4].nElems           = Ny-1
    boundary_meshes[2].ElemsNodes       = zeros(Ny-1,2)
    boundary_meshes[4].ElemsNodes       = zeros(Ny-1,2)
    for ii=1:Ny-1, jj=1:2
        boundary_meshes[2].ElemsNodes[ii,jj]    = Nx + (ii+jj-2)*Nx
        boundary_meshes[4].ElemsNodes[ii,jj]    = 1 + (Ny-ii-jj+1)*Nx
    end

    TrMesh_Process!(mesh)
    
    #Return:
    return mesh

end
=#

#Create mesh:
function Tr12Mesh_CreateFromGrid(xv::Vector{Float64})

    #Allocate outputs:
    nBoundaries             = 2
    mesh                    = TrMesh()
    boundary_meshes         = Vector{TrBmesh}(undef, nBoundaries)
    
    #Set up some fields:
    mesh.dim                = 1
    mesh.VertsPerElem       = 2
    mesh.NodesPerElem       = 2
    mesh.order              = 1
    mesh.nBounds            = nBoundaries
#     mesh.bmesh              = boundary_meshes
#     for ii=1:nBoundaries
#         boundary_meshes[ii]                 = TrBmesh()
#         boundary_meshes[ii].dim             = 1
#         boundary_meshes[ii].VertsPerElem    = 1
#         boundary_meshes[ii].NodesPerElem    = 1
#         boundary_meshes[ii].order           = 1
#         boundary_meshes[ii].nVerts          = 0
#         boundary_meshes[ii].nNodes          = 0
#         boundary_meshes[ii].nElems          = 0
#         boundary_meshes[ii].ElemsNodes      = zeros(0,2)
#     end

    #--------------------------------------------------------------
    #CREATE LINEAR MESH:

    #Mesh nodes:
    Nx                  = length(xv)
    mesh.NodesCoords    = Matrix{Float64}(xv)
    mesh.nVerts         = Nx
    mesh.nNodes         = Nx

    #Inner elements:
    mesh.nElems         = Nx-1
    mesh.ElemsNodes     = zeros(Int,mesh.nElems,2)
    iElem               = 1
    for ii=1:mesh.nElems
        mesh.ElemsNodes[iElem,1]    = ii
        mesh.ElemsNodes[iElem,2]    = ii+1
    end

    #Boundaries:
#     boundary_meshes[1].nElems           = Nx-1
#     boundary_meshes[3].nElems           = Nx-1
#     boundary_meshes[1].ElemsNodes       = zeros(Nx-1,2)
#     boundary_meshes[3].ElemsNodes       = zeros(Nx-1,2)
#     for ii=1:Nx-1, jj=1:2, 
#         boundary_meshes[1].ElemsNodes[ii,jj]    = ii+jj-1
#         boundary_meshes[3].ElemsNodes[ii,jj]    = (Nx-ii-jj+2) + (Ny-1)*Nx
#     end
#     boundary_meshes[2].nElems           = Ny-1
#     boundary_meshes[4].nElems           = Ny-1
#     boundary_meshes[2].ElemsNodes       = zeros(Ny-1,2)
#     boundary_meshes[4].ElemsNodes       = zeros(Ny-1,2)
#     for ii=1:Ny-1, jj=1:2
#         boundary_meshes[2].ElemsNodes[ii,jj]    = Nx + (ii+jj-2)*Nx
#         boundary_meshes[4].ElemsNodes[ii,jj]    = 1 + (Ny-ii-jj+1)*Nx
#     end

#     TrMesh_Process!(mesh)
    
    #Return:
    return mesh

end

#Create PSpace of given order associated with given mesh:
function Tr12PSpace(mesh::TrMesh, order::Int)

    if order<=0
        error("order must be positive")
    end
    
    PSpace              = TrPSpace()
    PSpace.mesh         = mesh
    nElems              = mesh.nElems
    PSpace.order        = order
    PSpace.DofPerElem   = order+1
    PSpace.nDof         = nElems*order + 1
    PSpace.nDofU        = nElems12 + 1
#     PSpace.xi           = TrElem_ChebyshevNodes(order)
#     PSpace.Lag_PKD      = Lag_PKDCoefficients(order, PSpace.xi)

    #Set ElemsDof and NodesCoords:
    PSpace.ElemsDof     = zeros(mesh.nElems, PSpace.DofPerElem)
    PSpace.NodesCoords  = zeros(PSpace.nDof, 1)
    #Loop elements:
    for ii=1:nElems
        #Tr elements 2*ii-1 and 2*ii:
        PSpace.ElemsDof[ii,1]           = ii
        PSpace.ElemsDof[ii,2]           = ii+1
        #Inner nodes:
        for jj=1:order-1
            PSpace.ElemsDof[ii,2+jj]    = nElems12+1 + (ii-1)*(order-1) + jj
        end
    end 
    display(PSpace.ElemsDof)
    display(PSpace.NodesCoords)
    error("")
    #Set ElemsDof and NodesCoords at mesh edges:
    xiv_mesh            = ChebyNodes(-1.0, 1.0, mesh.order+1)
    xiv_mesh            = vcat(-1.0, 1.0, xiv_mesh[2:mesh.order]) #Careful: Lagrangian nodes are defined in this order
    Lag_Leg             = Lag_LegCoefficients(mesh.order, xiv_mesh)
    xiv_dof             = ChebyNodes(-1.0, 1.0, PSpace.order+1)[2:PSpace.order]
    Lm                  = PolyLeg(xiv_dof, mesh.order) * Lag_Leg
    PSpace.ElemsDof     = hcat(Vector{Int}(1:nElems12), Vector{Int}(1:nElems12), 
                            zeros(mesh.nElems, PSpace.DofPerElem-3))
    PSpace.NodesCoords  = vcat(mesh.NodesCoords[1:mesh.nVerts,:], 
                            zeros(PSpace.nDof-mesh.nVerts, 2))
    @inbounds for iEdge=1:mesh.nEdges
    
        #Mesh nodes and elements:
        mesh_nodes                      = mesh.EdgesNodes[iEdge,:]
        x1v                             = view(mesh.NodesCoords,mesh_nodes,1)
        x2v                             = view(mesh.NodesCoords,mesh_nodes,2)
        elem1                           = mesh.EdgesElems[iEdge,1]
        face1                           = mesh.EdgesFaces[iEdge,1]
        elem2                           = mesh.EdgesElems[iEdge,2]
        face2                           = mesh.EdgesFaces[iEdge,2]
        
        #Insert dof:
        for iDof=1:PSpace.order-1
            
            dof                         = mesh.nVerts + (iEdge-1)*(PSpace.order-1) + iDof
            for iNode=1:mesh.order+1
                PSpace.NodesCoords[dof,1]   += Lm[iDof,iNode]*x1v[iNode]
                PSpace.NodesCoords[dof,2]   += Lm[iDof,iNode]*x2v[iNode]
            end
            PSpace.ElemsDof[elem1, 3+(face1-1)*(PSpace.order-1)+iDof]  = dof
            if elem2>0
                PSpace.ElemsDof[elem2, 3+face2*(PSpace.order-1)+1-iDof]= dof
            end
        
        end
        
    end
    
    #Set ElemsDof and NodesCoords inside elements:
    xim_mesh    = mesh.xi
    xim_dof     = TrElem_ChebyshevNodes(PSpace.order)[3*PSpace.order+1:PSpace.DofPerElem,:]
    aux0        = mesh.nVerts+mesh.nEdges*(PSpace.order-1)
    aux1        = PSpace.DofPerElem-3*PSpace.order
    Lag_PKD     = Lag_PKDCoefficients(mesh.order, xim_mesh)
    Lm          = PKD_Nm(xim_dof, mesh.order)*Lag_PKD
    @inbounds for iElem=1:mesh.nElems
        x1          = view(mesh.ElemsCoords,iElem,1:2:2*mesh.NodesPerElem-1)
        x2          = view(mesh.ElemsCoords,iElem,2:2:2*mesh.NodesPerElem)
        for iDof=1:aux1
            dof                                         = aux0 + (iElem-1)*aux1 + iDof
            for iNode=1:mesh.NodesPerElem
                PSpace.NodesCoords[dof,1]               += x1[iNode]*Lm[iDof,iNode]
                PSpace.NodesCoords[dof,2]               += x2[iNode]*Lm[iDof,iNode]
            end
            PSpace.ElemsDof[iElem,3*PSpace.order+iDof]  = dof 
        end
        
    end
    
    return PSpace
    
end

#---------------------------------------------------------------

#=
function Tr12PBSpace(mesh::TrMesh, order::Int)

    if order<=0
        error("Order must be negative")
    end
    
    PBSpace             = TrPBSpace()
    PBSpace.mesh        = mesh
    PBSpace.order       = order
    PBSpace.PSpace      = Tr12PSpace(mesh, order)
    PBSpace.BSpace      = Tr12BSpace(mesh, order)
    PBSpace.DofPerElem  = PBSpace.PSpace.DofPerElem + PBSpace.BSpace.DofPerElem
    PBSpace.nDof        = PBSpace.PSpace.nDof + PBSpace.BSpace.nDof
    PBSpace.nDofU       = PBSpace.PSpace.nDofU
    PBSpace.ElemsDof    = hcat(PBSpace.PSpace.ElemsDof, PBSpace.BSpace.ElemsDof.+PBSpace.PSpace.nDof)
    PBSpace.dofP        = 1:PBSpace.PSpace.DofPerElem
    PBSpace.dofB        = PBSpace.PSpace.DofPerElem+1:PBSpace.DofPerElem
    return PBSpace
    
end

function Tr12PSpace(mesh::TrMesh, order::Int)

    if order<=0
        error("order must be positive")
    end
    
    #Number of 1/2 D elements:
    nElems12            = div(mesh.nElems,2)
    if rem(mesh.nElems,2)!=0
        error("Number of mesh elements must be multiple of 2. Check mesh")
    end 
    PSpace              = TrPSpace()
    PSpace.mesh         = mesh
    PSpace.order        = order
    order               = -order
    PSpace.DofPerElem   = order+1
    PSpace.nDof         = nElems12*order + 1
    PSpace.nDofU        = nElems12 + 1
#     PSpace.xi           = TrElem_ChebyshevNodes(order)
#     PSpace.Lag_PKD      = Lag_PKDCoefficients(order, PSpace.xi)

    #Set ElemsDof and NodesCoords:
    PSpace.ElemsDof     = zeros(mesh.nElems, PSpace.DofPerElem)
    PSpace.NodesCoords  = zeros(PSpace.nDof, 2)
    #Loop 1D elements:
    for ii=1:nElems12
        #Tr elements 2*ii-1 and 2*ii:
        PSpace.ElemsDof[2*ii-1,1]       = ii
        PSpace.ElemsDof[2*ii,2]         = ii
        PSpace.ElemsDof[2*ii-1,2]       = ii+1
        PSpace.ElemsDof[2*ii,1]         = ii+1
        #Inner nodes:
        for jj=1:order-1
            PSpace.ElemsDof[2*ii-1,2+jj]        = nElems12+1 + (ii-1)*(order-1) + jj
            PSpace.ElemsDof[2*ii,order+2-jj]    = nElems12+1 + (ii-1)*(order-1) + jj
        end
    end 
    display(mesh.ElemsCoords)
    display(PSpace.ElemsDof)
    display(PSpace.NodesCoords)
    error("")
    #Set ElemsDof and NodesCoords at mesh edges:
    xiv_mesh            = ChebyNodes(-1.0, 1.0, mesh.order+1)
    xiv_mesh            = vcat(-1.0, 1.0, xiv_mesh[2:mesh.order]) #Careful: Lagrangian nodes are defined in this order
    Lag_Leg             = Lag_LegCoefficients(mesh.order, xiv_mesh)
    xiv_dof             = ChebyNodes(-1.0, 1.0, PSpace.order+1)[2:PSpace.order]
    Lm                  = PolyLeg(xiv_dof, mesh.order) * Lag_Leg
    PSpace.ElemsDof     = hcat(Vector{Int}(1:nElems12), Vector{Int}(1:nElems12), 
                            zeros(mesh.nElems, PSpace.DofPerElem-3))
    PSpace.NodesCoords  = vcat(mesh.NodesCoords[1:mesh.nVerts,:], 
                            zeros(PSpace.nDof-mesh.nVerts, 2))
    @inbounds for iEdge=1:mesh.nEdges
    
        #Mesh nodes and elements:
        mesh_nodes                      = mesh.EdgesNodes[iEdge,:]
        x1v                             = view(mesh.NodesCoords,mesh_nodes,1)
        x2v                             = view(mesh.NodesCoords,mesh_nodes,2)
        elem1                           = mesh.EdgesElems[iEdge,1]
        face1                           = mesh.EdgesFaces[iEdge,1]
        elem2                           = mesh.EdgesElems[iEdge,2]
        face2                           = mesh.EdgesFaces[iEdge,2]
        
        #Insert dof:
        for iDof=1:PSpace.order-1
            
            dof                         = mesh.nVerts + (iEdge-1)*(PSpace.order-1) + iDof
            for iNode=1:mesh.order+1
                PSpace.NodesCoords[dof,1]   += Lm[iDof,iNode]*x1v[iNode]
                PSpace.NodesCoords[dof,2]   += Lm[iDof,iNode]*x2v[iNode]
            end
            PSpace.ElemsDof[elem1, 3+(face1-1)*(PSpace.order-1)+iDof]  = dof
            if elem2>0
                PSpace.ElemsDof[elem2, 3+face2*(PSpace.order-1)+1-iDof]= dof
            end
        
        end
        
    end
    
    #Set ElemsDof and NodesCoords inside elements:
    xim_mesh    = mesh.xi
    xim_dof     = TrElem_ChebyshevNodes(PSpace.order)[3*PSpace.order+1:PSpace.DofPerElem,:]
    aux0        = mesh.nVerts+mesh.nEdges*(PSpace.order-1)
    aux1        = PSpace.DofPerElem-3*PSpace.order
    Lag_PKD     = Lag_PKDCoefficients(mesh.order, xim_mesh)
    Lm          = PKD_Nm(xim_dof, mesh.order)*Lag_PKD
    @inbounds for iElem=1:mesh.nElems
        x1          = view(mesh.ElemsCoords,iElem,1:2:2*mesh.NodesPerElem-1)
        x2          = view(mesh.ElemsCoords,iElem,2:2:2*mesh.NodesPerElem)
        for iDof=1:aux1
            dof                                         = aux0 + (iElem-1)*aux1 + iDof
            for iNode=1:mesh.NodesPerElem
                PSpace.NodesCoords[dof,1]               += x1[iNode]*Lm[iDof,iNode]
                PSpace.NodesCoords[dof,2]               += x2[iNode]*Lm[iDof,iNode]
            end
            PSpace.ElemsDof[iElem,3*PSpace.order+iDof]  = dof 
        end
        
    end
    
    return PSpace
    
end

=#
