include("../test_CompressibleFlow/test_CompressibleFlow.jl")
include("../PlotResults/PlotResults.jl")
include("TISolver.jl")

#cylinder(u0=0.1, nu=1e-3, kappa_rho_cv=2e-3, PlotFig=true, SaveRes=true, AndersonMemory=400, MaxIter=400, SC=2001, UseExact=2000, StartFrom=-1, AndersonUpdateType=2, PrecondType="L");

function cylinder(;
    u0::Float64=0.1, nu::Float64=1e-3, kappa_rho_cv::Float64=2e-3, 
    #
    FesOrder::Int=5, hpBound::Float64=0.05, hpCylinder::Float64=0.005, RCylinder::Float64=0.10, 
    SpaceAdapt::Bool=false, TolS::Float64=1e-4, 
    #
    AndersonUpdateType::Int=2, AndersonMemory::Int=400, 
    PrecondType::String="L", LSType::String="PILU0", 
    MaxIter::Int=100, UseExact::Int=-1, StartFrom::Int=-1, 
    #
    PlotFig::Bool=false, 
    PlotVars::Vector{String}=["rho", "M", "v", "p"], wFig::Float64=9.50, hFig::Float64=6.50, 
    SaveFig::Bool=false, 
    #
    SaveRes::Bool=true, 
    #
    SC::Int=0)
    
    #---------------------------------------------------------------------
    #PROBLEM DATA:
    
    #NOTE: The argument of the functions can be AbstractArray, and hence the output 
    #is a type-unstable AbstractArray. However, when FunctionWrapper is used, the 
    #argument is going to be <:AMF64 and the output a Matrix{Float64}.
    
    #Upwind conditions:
    gamma       = 1.4
    rho0        = 1.0
    p0          = 1.0
    
    function uLeft(t::Float64, x::Vector{<:AAF64})
        rho         = @. 0.0*x[1] + rho0
        rhovx       = @. 0.0*x[1] + rho0*u0
        rhovy       = @. 0.0*x[1]
        rhoE        = @. 0.0*x[1] + p0/(gamma-1) + 0.5*rhovx^2/rho
        return [ rho, rhovx, rhovy, rhoE ]
    end
    function uRight(t::Float64, x::Vector{<:AAF64})
        p           = @. 0.0*x[1] + p0
        return [ p ]
    end
    BC_left         = SubsonicInlet1(FWt11((t,x)->uLeft(t,x)))
    BC_right        = SubsonicOutlet1(FWt11((t,x)->uRight(t,x)))
    BC_walls        = SlipAdiabatic()
    BC_cyl          = NoSlipAdiabatic()
    
    #Initial guess and function to adapt the mesh:
    function u0fun(x::Vector{<:AAF64})
        rho         = @. 0.0*x[1] + rho0
        rhovx       = @. 0.0*x[1] + rho0*u0
        rhovy       = @. 0.0*x[1]
        rhoE        = @. 0.0*x[1] + p0/(gamma-1) + 0.5*rhovx^2/rho
        return [ rho, rhovx, rhovy, rhoE ]
    end
    
    #Create mesh:
    MeshFile                = "$(@__DIR__)/cylinder.db"
    
    #Structure with gas data:
    GasModel                = GasIdeal()
    GasModel.gamma          = gamma
    GasModel.epsilon        = 0.0
    GasModel.nu             = nu
    GasModel.beta           = 0.0
    GasModel.kappa_rho_cv   = kappa_rho_cv
    
    #----------------------------------------------------------
    #INITIAL CONDITION:
    
    t_ini                   = time()
    
    #Create solver structure:
    solver                  = LIRKHyp_Start(GasModel)
    solver.ProblemName      = "cylinder"
    solver.SC               = SC
    solver.MeshFile         = MeshFile
    solver.nBounds          = 5
    solver.FesOrder         = FesOrder
    solver.tf               = 0.0
    solver.TolA_min         = 1e-12
    solver.LSType           = LSType
    solver.LS_iters_max     = MaxIter
    solver.SpaceAdapt       = SpaceAdapt
    solver.TolS_max         = TolS
    solver.TolS_min         = 0.0
    
    #Set initial and boundary conditions:
    solver.u0fun        = FW11((x) -> u0fun(x)) 
    solver.BC           = [ BCW(BC_walls), BCW(BC_right), BCW(BC_walls), 
                            BCW(BC_left), BCW(BC_cyl) ]
    
    #Set up solver:
    ConvFlag            = LIRKHyp_InitialCondition!(solver, hmax=FesOrder*hpBound)

    #Mesh info:
    hmesh_min           = 2*minimum(_hmin(solver.mesh))
    hmesh_max           = 2*maximum(_hmax(solver.mesh))
    global_ratio        = hmesh_max/hmesh_min
    AR_max              = maximum(_hmax(solver.mesh)./_hmin(solver.mesh))
    println("h_min=", sprintf1("%.2E", hmesh_min), 
            ", h_max=", sprintf1("%.2E", hmesh_max), 
            ", global_ratio=", sprintf1("%.2E", global_ratio), 
        ", AR_max=", sprintf1("%.2E", AR_max))
        
    #----------------------------------------------------------
    #TEST SOLVER:
    
    #Impose exact solution:
    uv_exact            = NaN*1.0*solver.uv
    if UseExact>=0
        FileName        = "$(ResUbi)LIRKHyp_SC$(UseExact).jld2"
        if u0!=load(FileName, "u0")
            error("check arguments")
        elseif nu!=load(FileName, "nu")
            error("check arguments")
        elseif epsilon!=load(FileName, "epsilon")
            error("check arguments")
        elseif kappa_rho_cv!=load(FileName, "kappa_rho_cv")
            error("check arguments")
        end
        uv_exact        .= load(FileName, "solver").uv
    end
    
    #Starting guess:
    if StartFrom>=0
        FileName0           = "$(ResUbi)LIRKHyp_SC$(StartFrom).jld2"
        solver0             = load(FileName0, "solver")
        solver.uv           .= solver0.uv
    else 
        nDofP               = solver.fes.PSpace.nDof
        NodesCoords         = solver.fes.PSpace.NodesCoords
        xm                  = [ Matrix{Float64}(NodesCoords[:,1]), 
                                Matrix{Float64}(NodesCoords[:,2]) ]
        solver.uv           .= 0.0
        u0_Nodes            = u0fun(xm)
        for II=1:solver.nVars
            solver.u[II][1:nDofP]  .= u0_Nodes[II][:]
        end
    end    
    
    # Solution of  the steady state
    ConvFlag, fnorms, pnorms, 
        gnorms, errs,   = Steady_State_Solve!(solver,
                            AndersonUpdateType=AndersonUpdateType, 
                            AndersonMemory=AndersonMemory, 
                            PrecondType=PrecondType, 
                            uv_exact=uv_exact)
    
    #Plot gnorm vs iter
    viter               = Vector(0:length(gnorms)-1)
    
    #Plot norms:
    figure()
    semilogy(viter,gnorms, "b")
    semilogy(viter,pnorms, "g")
    semilogy(viter,fnorms, "r")
    semilogy(viter,errs, "c")
    legend(["g", "p", "f", latexstring("||u-u_{ex}||")], loc="best")
    xlabel(latexstring("Iter"))
    ylabel(latexstring("g"))
    grid("on")
    
    #Save results?
    if SaveRes 
        save("$(ResUbi)LIRKHyp_SC$(SC).jld2", "StudyCase", "cylinder",
            "u0", u0, "nu", nu, "kappa_rho_cv", kappa_rho_cv, 
            "hpCylinder", hpCylinder, "hpBound", hpBound, 
            "solver", save(solver), 
            "fnorms", fnorms, "gnorms", gnorms, "pnorms", pnorms, "errs", errs, 
            "AndersonMemory", AndersonMemory, "MaxIter", MaxIter, 
            "AndersonUpdateType", AndersonUpdateType, "PrecondType", PrecondType)
    end
    
    #Plot results?
    if PlotFig
        
        mFig        = length(PlotVars)
        nFig        = 1
        fig         = PyPlotSubPlots(mFig, nFig, left=0.9, right=0.4, bottom=1.1, top=1.0, 
                        w=wFig, h=hFig)
        
        #Loop plot variables:
        for ii=1:length(PlotVars)
            PyPlot.subplot(mFig, nFig, ii)
            PyPlot.cla()
            v_plot  = PlotContour(solver, solver.model, PlotVars[ii])
            PlotMesh!(solver.mesh, color="w")
            title(latexstring(LatexString(GasModel, PlotVars[ii])),
                fontsize=10)
            println(PlotVars[ii], ": min=", minimum(v_plot), ", max=", maximum(v_plot))
        end
        
    end
    
    return solver
    
end

#Create polygonal mesh with BAMG:
function TrMesh_cylinder_Create!(MeshFile::String;
    B1::Float64=1.0, B2::Float64=1.0, H1::Float64=1.0, H2::Float64=1.0, 
    hCylinder::Float64=0.01, hBound::Float64=0.1, R::Float64=0.25)
    
    #Check file extension:
    MeshFile_length     = length(MeshFile)
    if MeshFile[MeshFile_length-3:MeshFile_length]!=".geo"
        error("MeshFile extension must be .geo")
    end 

    #Number of points in cylinder:
    N           = Int(ceil(pi*R)/hCylinder)+1
    
    #Number of vertices:
    nVerts      = 4 + 2*N-2
    
    #Create auxiliary file with Bamg input:
    file_ptr 	= open(MeshFile, "w")
    write(file_ptr,"MeshVersionFormatted 0\n")
    write(file_ptr,"Dimension 2\n")
    write(file_ptr,"Vertices $(nVerts)\n")
    
    #Write vertices:
    write(file_ptr, "$(-B1) $(-H1) 1\n")
    write(file_ptr, "$(1.0+B2) $(-H1) 2\n")
    write(file_ptr, "$(1.0+B2) $(H2) 3\n")
    write(file_ptr, "$(-B1) $(H2) 4\n")
    thetav      = linspace(1.0*pi, 0.0, N)
    xv          = @. R*cos(thetav)
    yv          = @. R*sin(thetav)
    for ii=1:N
        write(file_ptr, "$(xv[ii]) $(yv[ii]) $(4+ii)\n")
    end
    for ii=1:N-2
        write(file_ptr, "$(xv[N-ii]) $(-yv[N-ii]) $(4+N+ii)\n")
    end
    
    #Write edges:
    write(file_ptr, "Edges $(nVerts)\n")
    write(file_ptr, "1 2 1\n")
    write(file_ptr, "2 3 2\n")
    write(file_ptr, "3 4 3\n")
    write(file_ptr, "4 1 4\n")
    for ii=1:2*N-3
        write(file_ptr, "$(4+ii) $(4+ii+1) 5\n")
    end
    write(file_ptr, "$(2*N+2) 5 5\n")
    
    #Force required vertices so the boundary does not disappear:
    write(file_ptr, "RequiredVertices $(nVerts)\n")
    for ii=1:nVerts
        write(file_ptr, "$ii\n")
    end
    
    #Set target h for vertices
    write(file_ptr, "hVertices\n")
    for ii=1:4
        write(file_ptr, "$hBound ")
    end
    for ii=1:2*N-2
        write(file_ptr, "$(2.0*hCylinder) ") #Set larger target h so it does not create too many nodes at the bondary
    end
    write(file_ptr,"\n")
    
    #Remove domain inside airfoil:
    write(file_ptr, "SubDomain 1\n")
    write(file_ptr, "2 1 1 10\n")
    
    close(file_ptr)
    
    return
    
end

function Contour_cylinder(SC::Int; SaveFig::Bool=false, w::Float64=6.50, h::Float64=w*1/2, 
    PlotVars::Vector{String}=["rho", "v", "p", "M"])
    
    TickSize                = 6.5
    
    #Define gas:
    GasModel                = GasIdeal()
    GasModel.gamma          = 1.4
    GasModel.epsilon        = 0.0
    GasModel.nu             = 0.0
    GasModel.beta           = 0.0
    GasModel.kappa_rho_cv   = 0.0

    FileName    = "$(ResUbi)LIRKHyp_SC$(SC).jld2"
    solver      = load(FileName, "solver")
            
    for ii=1:length(PlotVars)
    
#         figure()
#         PlotNodes3D(solver, GasModel, PlotVars[ii])
        
        #Numerical solution:
#         PyPlotFigure(w=w, h=h+0.7, bottom=0.0, top=0.7, left=0.0, right=0.0)
#         title(latexstring(LatexString(GasModel, PlotVars[ii])), fontsize=TickSize)
        PyPlotFigure(w=w, h=h+0.2, bottom=0.1, top=0.1, left=0.0, right=0.0)
        v_plot  = PlotContour(solver, GasModel, PlotVars[ii], delta=1e-4, Nz=1000, nSubtriangles=5*solver.fes.order)
#         PlotMesh!(solver.mesh, color="w")
        if PlotVars[ii]=="v"
            text(-0.95, 0.80, latexstring("|| \\mathbf{v} ||_2"), color="k", fontsize=TickSize)
        else
            text(-0.95, 0.80, latexstring(LatexString(GasModel, PlotVars[ii])), color="k", fontsize=7.5)
        end
        tick_params(axis="both", which="both", labelsize=TickSize)
        axis("off")
        axis("equal")
        if SaveFig
            savefig("$(FigUbi)SC$(SC)_Contour_$(PlotVars[ii]).png", dpi=800, pad_inches=0)
        end
    
        #Colorbar (Careful: if the colorbar is small, visualization in screen is different 
        #from saved figure).
#         PyPlotFigure(w=1.2, h=h+0.7, bottom=0.1, top=0.1+0.7, left=0.7, right=0.2)
        PyPlotFigure(w=1.2, h=h+0.2, bottom=0.1+0.1, top=0.1+0.1, left=0.7, right=0.2)
        PyPlotColorbar!(max(0.0,minimum(v_plot)-1e-10), maximum(v_plot)+1e-10, 4, tickformat="%.2f", 
            ticksize=TickSize)
        if SaveFig
            savefig("$(FigUbi)SC$(SC)_Colorbar_$(PlotVars[ii]).png", dpi=800, pad_inches=0)
        end
#         title("", fontsize=10)
            
        println(PlotVars[ii], ": min=", minimum(v_plot), ", max=", maximum(v_plot))
        
    end
    
    return
    
end

function Mesh_cylinder(SC::Int; SaveFig::Bool=false, w::Float64=8.50, h::Float64=w*1/2)

    FileName    = "$(ResUbi)LIRKHyp_SC$(SC).jld2"
    solver      = load(FileName, "solver")
    
    PyPlotFigure(w=w, h=h, bottom=0.0, top=0.0, left=0.0, right=0.0)
#     PlotContour(0.0*solver.u[1], solver.fes, cmap="jet", zv=[1.0, 2.0, 3.0]) #Plot in white. Otherwise, 
    PlotMesh!(solver.mesh, color="k") 
    tick_params(axis="both", which="both", labelsize=TickSize)
    xlim(-1,3)
    ylim(-1,1)
    axis("off")
#     axis("equal")
    if SaveFig
        savefig("$(FigUbi)SC$(SC)_Mesh.png", dpi=800, pad_inches=0)
    end
    
    Rlim    = 0.30
    xlimv   = [-Rlim, Rlim]
    ylimv   = xlimv
    hZoom   = h
    wZoom   = hZoom*(xlimv[2]-xlimv[1])/(ylimv[2]-ylimv[1])
    #
    PyPlotFigure(w=wZoom+0.2, h=hZoom, bottom=0.0, top=0.0, left=0.2, right=0.0)
#     PlotContour(0.0*solver.u[1], solver.fes, cmap="jet", zv=[1.0, 2.0, 3.0])
    PlotMesh!(solver.mesh, color="k") 
    xlim(xlimv)
    ylim(ylimv)
    tick_params(axis="both", which="both", labelsize=TickSize)
    axis("off")
    if SaveFig
        savefig("$(FigUbi)SC$(SC)_MeshZoom.png", dpi=800, pad_inches=0)
    end
    
    return
    
end

#---------------------------
#=

In BAMG (Bidimensional Anisotropic Mesh Generator), subdomains are defined inside the geometry file (DB Mesh format) using the SubDomain (or SubDomainFromGeom) keyword, which identifies a closed region by referencing one of its boundary edges, an orientation, and a subdomain ID. [1] (https://www.ljll.fr/hecht/ftp/bamg/bamg.pdf), [2] (https://man.freebsd.org/cgi/man.cgi?query=bamg&sektion=1&manpath=Debian+13.6.0)

Syntax

Add the SubDomain block after your Vertices and Edges sections: [1] (https://www.researchgate.net/publication/228965458_bamg_Bidimensional_anisotropic_mesh_generator), [2] (https://man.freebsd.org/cgi/man.cgi?query=bamg&sektion=1&manpath=Debian+13.6.0)
text
SubDomain nd
2  ie_1  orient_1  id_1
2  ie_2  orient_2  id_2
...
2  ie_nd orient_nd id_nd
Usa el código con precaución.
• nd. Total number of subdomains you are defining. [1] (https://man.freebsd.org/cgi/man.cgi?query=bamg&sektion=1&manpath=Debian+13.6.0)
• 2. Entity type identifier (always 2 for a 2D geometric edge). [1] (https://www.researchgate.net/publication/228965458_bamg_Bidimensional_anisotropic_mesh_generator)
• ie_k. The 1-based index of an edge (from your Edges list) that borders the subdomain. [1] (https://www.ljll.fr/hecht/ftp/bamg/bamg.pdf), [2] (https://man.freebsd.org/cgi/man.cgi?query=bamg&sektion=1&manpath=Debian+13.6.0)
• orient_k. Orientation (1 or -1) indicating which side of edge ie_k the subdomain lies on:
	• 1 (Left side): As you walk from the edge's start vertex to its end vertex, the subdomain is to your left (standard counter-clockwise interior).
	• -1 (Right side): As you walk from the start vertex to the end vertex, the subdomain is to your right. [1] (https://www.ljll.fr/hecht/ftp/bamg/bamg.pdf), [2] (https://man.freebsd.org/cgi/man.cgi?query=bamg&sektion=1&manpath=Debian+13.6.0)
• id_k. An integer reference number (material/region ID) assigned to all mesh elements generated inside that subdomain. [1] (https://www.ljll.fr/hecht/ftp/bamg/bamg.pdf)

Example: Square with an Inner Hole or Inclusion

Suppose you have an outer square \([0,2]^2\) (vertices 1–4, edges 1–4) and an inner square \([0.5,1.5]^2\) (vertices 5–8, edges 5–8), both defined counter-clockwise:
text
MeshVersionFormatted 0
Dimension 2

Vertices 8
0.0 0.0 1
2.0 0.0 1
2.0 2.0 1
0.0 2.0 1
0.5 0.5 2
1.5 0.5 2
1.5 1.5 2
0.5 1.5 2

Edges 8
1 2 1
2 3 1
3 4 1
4 1 1
5 6 2
6 7 2
7 8 2
8 5 2

SubDomain 2
2 1  1 10
2 5  1 20
Usa el código con precaución.
• 2 1 1 10. Picks edge 1 (bottom outer edge 1 -> 2), looks to its left (1), and meshes the outer region with region ID 10.
• 2 5 1 20. Picks edge 5 (bottom inner edge 5 -> 6), looks to its left (1), and meshes the inner square with region ID 20.

Key Rules to Keep in Mind

• Creating holes. If you omit the second line (2 5 1 20) and only define SubDomain 1 for the outer region, BAMG will not mesh the interior of the inner square, effectively creating a hole.
• Default behavior. If you omit the SubDomain section completely, BAMG automatically meshes every bounded connected region formed by your edges.
• Mutually exclusive keywords. SubDomain and SubDomainFromGeom are equivalent in geometry files, but you cannot include both in the same file. [1] (https://www.ljll.fr/hecht/ftp/bamg/bamg.pdf), [2] (https://manpages.debian.org/testing/rheolef/bamg.1rheolef.en.html), [3] (https://man.freebsd.org/cgi/man.cgi?query=bamg&sektion=1&manpath=Debian+13.6.0), [4] (https://www.researchgate.net/publication/228965458_bamg_Bidimensional_anisotropic_mesh_generator)
If you share your current .geo / .msh geometry snippet or let me know whether you are trying to create a hole or assign multiple material regions, I can write out the exact SubDomain lines for your file.

=#
