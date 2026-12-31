include("test_CompressibleFlow.jl")
include("InputData/ReactiveGasAuxFunctions.jl")

#ShockFlame3_FXP(FesOrder=3, q=5.0, nu_hat=1e-7, D_hat=1e-7, kappa_rho_cv_hat=2e-7, ML=3.5, tf_hat=1e2, SaveRes=true, PlotFig=true, PlotVars=["Y_F", "Y_X", "Y_P", "rho", "p", "v", "RT", "M"], mFig=4, TolT=1e-4, RKMethod="KC35", hphat_min=1e-8, hphat_max=2e-1, SC=0, Deltat0hat=1e-8);

function ShockFlame3_FXP(; FesOrder::Int=3, 
    tf_hat::Float64=20.0, RKMethod::String="KC35",
    epsilon_hat::Float64=0e-2, nu_hat::Float64=1e-2, kappa_rho_cv_hat::Float64=0e-6, D_hat::Float64=1e-2, 
    YF0::Float64=1.0-1e-8, YX0::Float64=0.0,  
    delta_flame_hat::Float64=1.0, delta_shock_hat::Float64=max(epsilon_hat,nu_hat),
    q::Float64=5.0, ML::Float64=2.0, 
    RThatI::Float64=10.0, RThatB::Float64=10.0, #RThat=RT_a/RT_1, #1: means post-shock condition
    BIhat::Float64=2.5e-3, BBhat::Float64=4.4e5, BR::Float64=1.0, 
    Lx_hat::Float64=120.0, SpoungeBool::Bool=false, 
    #
    hphat_min::Float64=nu_hat, hphat_max::Float64=0.01, nElems_shock::Int=50,  
    #
    TolT::Float64=1e-4, Deltat0hat::Float64=1e-6,
    #
    PlotFig::Bool=false, MarkSF::Bool=true, wFig::Float64=9.50, hFig::Float64=6.50, 
    PlotVars::Vector{String}=String[], 
    SaveFig::Bool=false, Nt_SaveFig::Int=5, Deltathat_SaveFig::Float64=Inf,
    mFig::Int=max(1,length(PlotVars)), nFig::Int=Int(ceil(length(PlotVars)/mFig)), cmap::String="jet",
    #
    SaveRes::Bool=false, Nt_SaveRes::Int=typemax(Int), Deltathat_SaveRes::Float64=0.1, 
    #
    CSS::Float64=0.1, 
    #
    SC::Int=0, 
    LFact::Float64=1.0)     #LFact is for debugging

    #---------------------------------------------------------------------
    #PROBLEM DATA:
    
    #Fuel state:
    gamma           = 1.4
    p0              = 1.0
    RT0             = 1.0
    rho0            = p0/RT0
    Q0              = q*gamma/(gamma-1)*RT0/YF0
    
    #Burned gas state:
    RTL             = (1.0+q)*RT0
    pL              = p0
    rhoL            = pL/RTL
    YFL             = 0.0
    
    #Conditions at the right:
    uL              = ML*sqrt(gamma*RTL)
    rhoR            = rhoL / ( (gamma-1.0)/(gamma+1.0) + 2.0/(gamma+1.0)/ML^2 )
    uR              = rhoL*uL/rhoR
    pR              = pL+rhoL*uL^2-rhoR*uR^2
    YFR             = 0.0
    u0              = uL
    RTR             = pR/rhoR
    
    #Chapman--Jouget state with same incoming conditions:
    Min, rhoin, uin, pin, rhoCJ, uCJ, pCJ, _ = ChapmanJouget(gamma,q)
    rhoCJ           *= rho0/rhoin
    pCJ             *= p0/pin
    RTCJ            = pCJ/rhoCJ
    uCJ             *= sqrt(p0/rho0) / sqrt(pin/rhoin)
    
    #Characteristic velocity, time and length:
    uc              = sqrt(RT0)
    tc              = 1.0/BR
    Lc              = uc*tc
    
    #Update Deltats:
    tf              = tf_hat * tc
    Deltat_SaveFig  = Deltathat_SaveFig * tc
    Deltat_SaveRes  = Deltathat_SaveRes
    Deltat0         = Deltat0hat * tc
    
    #Define domain:
    delta_flame         = delta_flame_hat * Lc
    delta_shock         = delta_shock_hat * Lc
    Lx                  = Lx_hat * Lc
    x2                  = Lx
#     y2                  = 1.0*delta_flame
    y2                  = 10*hphat_min * Lc * FesOrder
    x0_flame            = 10.0*delta_flame
    x0_shock            = 20.0*delta_flame
    
    #Define mesh:
    hmin                = hphat_min * Lc * FesOrder
    hmax                = hphat_max * Lc * FesOrder
    #
    #Transition from hmin to hmax in 20 elements:
    nElems_trans        = 20
    hv, sv,             = GeometricProgressionGrid(hmin, hmax, nElems_trans)
    L_trans             = sv[nElems_trans+1]
    #
    #[0, x0_shock-10*delta_shock-L_transition], constant size hmax 
    Naux                = Int(ceil((x0_shock-20*delta_shock-L_trans)/hmax))
    xv_mesh             = linspace(0.0, x0_shock-20*delta_shock-L_trans, Naux+1)
    #[., x0_shock-10*delta_shock], transition, 
    append!(xv_mesh, x0_shock-20*delta_shock-L_trans.+cumsum(hv[nElems_trans:-1:2]))
    #[., x0_shock+10*delta_shock], constant size hmin 
    Naux                = Int(ceil(40*delta_shock/hmin))
    append!(xv_mesh, linspace(x0_shock-20*delta_shock, x0_shock+20*delta_shock, Naux+1))
    #[., x0_shock+10*delta_shock+L_trans], transition:
    append!(xv_mesh, x0_shock+20*delta_shock.+cumsum(hv[1:nElems_trans-1]))
    #[., xR], constant size hmax:
    Naux                = Int(ceil((x2-(x0_shock+20*delta_shock))/hmax))
    append!(xv_mesh, linspace(x0_shock+20*delta_shock+L_trans, x2, Naux+1))
    nElems              = length(xv_mesh)-1
    hv_mesh             = diff(xv_mesh)
    #Plot?
    if false
        xv_mesh_center  = 0.5*(xv_mesh[1:nElems]+xv_mesh[2:nElems+1])
        figure()
        semilogy(xv_mesh_center, hv_mesh, "-xb")
        title("h(x)")
        #
        figure()
        plot(xv_mesh, 0:nElems)
        title("Accumulated elements (x)")
        error("")
    end
    
    #Generate mesh:
    println("nElems=", nElems)
    if nElems>4000
        println("Too many elements")
        return
    elseif any(hv_mesh.<0.0)
        error("Some elements have negative length")
    end
    mesh            = TrMesh_CreateFromGrid(xv_mesh, [0.0, y2])       
    
    #Define diffusivities:
    function nu_fun(t::Float64, x::Vector{Matrix{Float64}})
        c_min       = nu_hat * Lc^2 / tc
        c_max       = c_min * hphat_max/hphat_min
        cmat        = @. SmoothHeaviside(x[1]-(x0_shock-15*delta_shock), delta_shock, c_max, c_min) + 
                        SmoothHeaviside(x[1]-(x0_shock+15*delta_shock), delta_shock, 0.0, c_max-c_min)
        return cmat
    end
    function kappa_rho_cv_fun(t::Float64, x::Vector{Matrix{Float64}})
        c_min       = kappa_rho_cv_hat * Lc^2 / tc
        c_max       = c_min * hphat_max/hphat_min
        cmat        = @. SmoothHeaviside(x[1]-(x0_shock-15*delta_shock), delta_shock, c_max, c_min) + 
                        SmoothHeaviside(x[1]-(x0_shock+15*delta_shock), delta_shock, 0.0, c_max-c_min)
        return cmat
    end
    function D_fun(t::Float64, x::Vector{Matrix{Float64}})
        c_min       = D_hat * Lc^2 / tc
        c_max       = c_min * hphat_max/hphat_min
        cmat        = @. SmoothHeaviside(x[1]-(x0_shock-15*delta_shock), delta_shock, c_max, c_min) + 
                        SmoothHeaviside(x[1]-(x0_shock+15*delta_shock), delta_shock, 0.0, c_max-c_min)
#         figure()
#         semilogy(x[1], cmat, ".b")
#         error("")
        return cmat
    end
    
    #Define gas:
    GasModel                    = GasFXP()
    GasModel.epsilon            = epsilon_hat * Lc^2 / tc
    GasModel.gamma              = gamma
    GasModel.nu                 = 0.0
    GasModel.beta               = 0.0
    GasModel.kappa_rho_cv       = 0.0
    GasModel.hfF                = 0.0
    GasModel.hfX                = 0.0
    GasModel.hfP                = -Q0
    GasModel.D                  = 0.0
    GasModel.BR                 = BR
    GasModel.BI                 = BIhat * GasModel.BR 
    GasModel.BB                 = BBhat * GasModel.BR/rhoCJ
    GasModel.RTI                = RThatI * RTCJ
    GasModel.RTB                = RThatB * RTCJ
    GasModel.nu_fun             = nu_fun
    GasModel.kappa_rho_cv_fun   = kappa_rho_cv_fun
    GasModel.D_fun              = D_fun
    
    #Initial conditions:
    function u0fun(x::Vector{Matrix{Float64}})
        
        rhoYF           = @mlv SmoothHeaviside(x[1]-x0_flame, delta_flame, rho0*YF0, 0.0)
        rhoYX           = @mlv SmoothHeaviside(x[1]-x0_flame, delta_flame, rho0*YX0, 0.0)
        rhoYP           = @mlv SmoothHeaviside(x[1]-x0_flame, delta_flame, rho0*(1-YF0-YX0), rhoL) + 
                                SmoothHeaviside(x[1]-x0_shock, delta_shock, 0.0, rhoR-rhoL)
        rhovx           = @mlv SmoothHeaviside(x[1]-x0_flame, delta_flame, rho0*u0, rhoL*uL) + 
                                SmoothHeaviside(x[1]-x0_shock, delta_shock, 0.0, rhoR*uR-rhoL*uL)
        rhovy           = @mlv 0.0*x[1]
        rhoE            = @mlv (SmoothHeaviside(x[1]-x0_flame, delta_flame, p0, pL) + 
                                SmoothHeaviside(x[1]-x0_shock, delta_shock, 0.0, pR-pL)) / (gamma-1.0) + 
                                0.5*rhovx^2/(rhoYF+rhoYX+rhoYP) - rhoYP*Q0
        return [rhoYF, rhoYX, rhoYP, rhovx, rhovy, rhoE]
        
    end
    
    #Boundary conditions:
    BC_walls        = SlipAdiabatic()
    function pOutlet(t::Float64, x::Vector{Matrix{Float64}})
        
        p           = @mlv 0.0*x[1]+pR
        return [p]
        
    end
    function uInlet(t::Float64, x::Vector{Matrix{Float64}})
        
        uIn         = u0fun([0.0*x[1],x[2]])    #Take into account that domain is moving
        AddVelocity!(uIn, -xsdot)   #xsdot is modified externally
        return uIn
        
    end
    BC_outlet       = SubsonicOutlet1(FWt11((t,x)->pOutlet(t,x)))
    BC_inlet        = SupersonicInlet1(FWt11((t,x)->uInlet(t,x)))
    
    #Spounge boundary condition:
    #Add a source term Q_alpha = - sigma(t,x) * (u_alpha - uBC(t))
    function SpoungeFun(t::Float64, x::Vector{Matrix{Float64}})
    
        Lc_sp       = 10.0
        lambda      = abs(uR) + sqrt(gamma*RTR)
        tc_sp       = Lc_sp/lambda         #Characteristic wave propagation time 
        sigma       = @tturbo @. 2.0/tc_sp * exp(-5*(x[1]-Lx)^2/(Lc_sp^2))
        uBC         = [ 0.0, 0.0, rhoR, rhoR*uR, 0.0, pR/(gamma-1.0) + 0.5*rhoR*uR^2 - rhoR*Q0 ]
        
#         figure()
#         plot3D(x[1][:], x[2][:], sigma[:], ".b")
#         error("")
        
        return sigma, uBC
        
    end
    GasModel.SpoungeBool    = SpoungeBool
    GasModel.SpoungeFun     = SpoungeFun
    
    #---------------------------------------------------------------------
    #PRE-PROCESS STAGE:
    
    #Load LIRKHyp solver structure with default data. Modify the default data if necessary:
    solver                  = LIRKHyp_Start(GasModel)
    solver.ProblemName      = "ShockFlame_FXP"
    solver.SC               = SC
    solver.nBounds          = 4
    solver.FesOrder         = FesOrder
    solver.RKMethod         = RKMethod
    solver.Deltat0          = Deltat0
    solver.tf               = tf
    solver.SpaceAdapt       = false
    solver.TolT             = TolT
    if RKMethod=="KC35"
        solver.LSType       = "PILU0"
    else
        solver.LSType       = "SCILU0_GMRES"
    end
    
    #Set initial and boundary conditions:
    solver.u0fun        = FW11((x) -> u0fun(x)) 
    solver.BC           = [BCW(BC_walls), BCW(BC_outlet), BCW(BC_walls), BCW(BC_inlet)]
    
    #-----------------------------------------------------------------------------
    #INITIAL CONDITION:
    
    #Compute initial condition:
    ConvFlag            = LIRKHyp_InitialCondition!(solver, mesh)
#     CheckJacobian(solver, Plot_dQ_du=true)
#     return
    
    #Reference values of p and YF:
    pref, YFref         = pYref_ShockFlame(solver)
    
    #Location of shock and flame and relative Mach number:
    xs, xf              = xsxf_ShockFlame(solver, pref, YFref)
    tv                  = [ 0.0 ]
    xsv                 = [ xs ]
    xfv                 = [ xf ]
    #Mrel and xsdot are not smoothed here:
    Mrel                = NaN
    Mrelv               = [ Mrel ]
    xsdot               = 0.0       #assume shock is steady
    xsdotv              = [ 0.0 ]
    #Location of the reference system in absolute coordinates:
    xRefSystem          = 0.0
    xRefSystemv         = [ 0.0 ]
        
    #Function to plot solution:
    figv                = Vector{Figure}(undef,4)
    if PlotFig
        figv[1]         = PyPlotSubPlots(mFig, nFig, w=wFig, h=hFig, left=0.9, right=0.4, bottom=1.1, top=1.0)
        for ii=2:length(figv)
            figv[ii]    = figure()
        end
    end    
    t_lastFig           = 0.0
    ct_SaveFig          = 0
    nb_SaveFig          = 0
    function PlotSol()
    
        ct_SaveFig      += 1
        
        if PlotFig && ( solver.t-t_lastFig>=Deltat_SaveFig || 
                        ct_SaveFig==Nt_SaveFig || solver.t==tf || solver.t==0.0 )
        
            println("Plotting")
            
            figure(figv[1].number)
    
            #Loop plot variables:
            for ii=1:length(PlotVars)
            
                PyPlot.subplot(mFig, nFig, ii)
                PyPlot.cla()

                splot_fun(x1,x2)    = @mlv x1
                v_plot              = PlotNodes(splot_fun, solver, PlotVars[ii])
                xlabel(latexstring("x_1"), fontsize=10)
                title(latexstring(LatexString(GasModel, PlotVars[ii]),
                    "; t^n=", sprintf1("%.2e", solver.t)), 
                    fontsize=10)
                    
                if MarkSF
                    plot([xf-xRefSystem, xf-xRefSystem], [0.9*minimum(v_plot), 1.1*maximum(v_plot)], "--r")
                    plot([xs-xRefSystem, xs-xRefSystem], [0.9*minimum(v_plot), 1.1*maximum(v_plot)], "--g")
                end
                
                println(PlotVars[ii], ": min=", minimum(v_plot), ", max=", maximum(v_plot))
                
            end
            if SaveFig
                savefig("$(VideosUbi)ShockFlame_FXP_SC$(SC)_$(nb_SaveFig).png", dpi=400, pad_inches=0)
            end
        
            figure(figv[2].number)
            PyPlot.cla()
            plot(solver.mesh)
#             xv_mesh_center  = 0.5*(xv_mesh[1:length(xv_mesh)-1] + xv_mesh[2:length(xv_mesh)])
#             semilogy(xv_mesh_center, diff(xv_mesh), ".-b")
            title(latexstring("t^n=", sprintf1("%.2e", solver.t), 
                    ", nElems=", sprintf1("%d", solver.mesh.nElems)), 
                    fontsize=10)
            if SaveFig
                savefig("$(VideosUbi)ShockFlame_FXP_Mesh$(SC)_$(nb_SaveFig).png", dpi=400, pad_inches=0)
            end
            
            figure(figv[3].number)
            PyPlot.cla()
            semilogy(solver.tv, solver.etaSv, ".-b")
            semilogy(solver.tv, solver.etaTv, ".-g")
            semilogy(solver.tv, solver.etaAv, ".-r")
            if true
                validv  = solver.validv .== 1
                semilogy(solver.tv[validv], solver.etaSv[validv], "sb")
                semilogy(solver.tv[validv], solver.etaTv[validv], "sg")
                semilogy(solver.tv[validv], solver.etaAv[validv], "sr")
            end
            legend(["space", "time", "algebraic"])
            xlabel(L"t")
            if SaveFig && solver.t==tf
                savefig("$(VideosUbi)ShockFlame_FXP_Errors$(SC)_$(nb_SaveFig).png", dpi=400, pad_inches=0)
            end
            
            figure(figv[4].number)
            PyPlot.cla()
            #
            PyPlot.subplot(1, 2, 1)
            plot(tv, xsdotv, "-xg")
            ylim(-0.5, 2.5)
            xlabel(L"t")
            #
            PyPlot.subplot(1, 2, 2)
            plot(tv, Mrelv, "-xb")
            ylim(-0.5, 1.5*ML)
            xlabel(L"t")
            #
            if SaveFig && solver.t==tf
                savefig("$(VideosUbi)ShockFlame_FXP_Errors$(SC)_$(nb_SaveFig).png", dpi=400, pad_inches=0)
            end
            
            #=
            figure(figv[4].number)
            semilogy(solver.tv, solver.nElemsv, ".-b")
            if true
                validv  = solver.validv .== 1
                semilogy(solver.tv[validv], solver.nElemsv[validv], "sb")
            end
            xlabel(L"t")
            ylabel(L"N_E")
            if SaveFig && solver.t==tfv[length(tfv)]
                savefig("$(VideosUbi)ShockFlame_FXP_NE$(SC)_$(NSave).png", dpi=400, pad_inches=0)
            end
            =#
            
            t_lastFig           += Deltat_SaveFig
            ct_SaveFig          = 0
            nb_SaveFig          += 1
            
            println("Plot finished")
            
        end
        return
        
    end
    PlotSol()
    
    #Function to save intermediate results:
    t_lastRes           = -Deltat_SaveRes
    ct_SaveRes          = 0
    nb_SaveRes          = 0
    function SaveSol()
        
        ct_SaveRes      += 1 
        if SaveRes && ( solver.t-t_lastRes>=Deltat_SaveRes || 
                        ct_SaveRes==Nt_SaveRes || solver.t==tf || solver.t==0.0 )
            save("$(ResUbi)LIRKHyp_SC$(SC)_$(nb_SaveRes).jld2", "StudyCase", "ShockFlame_FXP",
                "ConvFlag", ConvFlag, "solver", save(solver), 
                "epsilon", GasModel.epsilon, "nu", GasModel.nu, "kappa_rho_cv", GasModel.kappa_rho_cv, "gamma", gamma, 
                "YF0", YF0,
                "delta_flame", delta_flame, "delta_shock", delta_shock, 
                "q", q, "ML", ML,
                "D", GasModel.D, "BI", GasModel.BI, "BR", GasModel.BR, "BB", GasModel.BB, 
                "RTI", GasModel.RTI, "RTB", GasModel.RTB, "Q0", -GasModel.hfP, 
                "rhoCJ", rhoCJ, "pCJ", pCJ, "RTCJ", RTCJ, "uCJ", uCJ, 
                "x2", x2, "y2", y2,
                "TolS", solver.TolS_max, "TolT", TolT, 
                "tv", tv, "xsv", xsv, "xfv", xfv, "Mrelv", Mrelv, 
                "xRefSystemv", xRefSystemv)
            t_lastRes   += Deltat_SaveRes
            ct_SaveRes  = 0
            nb_SaveRes  += 1
        end
        if SaveRes && solver.t==tf
            save("$(ResUbi)LIRKHyp_SC$(SC)_info.jld2", "nb_SaveRes", nb_SaveRes-1)
        end
        return
        
    end
    SaveSol()
    
    #-----------------------------------------------------------------------------
    #MARCH IN TIME:
    
    while solver.t<tf
    
        #Trick: for this time step, assume system moves with the shock, i.e., 
        #sum a velocity -xsdot. Note that boundary conditions are automatically modified:
        AddVelocity!(solver, -xsdot)
        
        #Solve time step:
        if uppercase(RKMethod)=="KC35"
            ConvFlag    = IRK_Step!(solver, ComputeEtaS=false)
        else
            ConvFlag    = LIRKHyp_Step!(solver, DEq_MaxIter=0, ComputeEtaS=false)
        end        
        if ConvFlag<=0
            break
        end
        
        #Undo the change:
        AddVelocity!(solver, xsdot)
        #Note that we still have to take into account the motion of the mesh nodes.
        
        #Location of shock and flame, and relative Mach number to the shock speed:
        xs, xf              = xsxf_ShockFlame(solver, pref, YFref)
        xRefSystem          += xsdot*solver.Deltat
        push!(xRefSystemv, xRefSystem)
        xs                  += xRefSystem
        xf                  += xRefSystem
        push!(tv, solver.t)
        push!(xsv, xs)
        push!(xfv, xf)
        Nt                  = length(tv)
        xsdot               = (xsv[Nt]-xsv[Nt-1])/(tv[Nt]-tv[Nt-1])
        Mrel                = (u0-xsdot)/sqrt(gamma*RT0)
        push!(xsdotv, xsdot)
        push!(Mrelv, Mrel)
        
        PlotSol()
        SaveSol()
        
    end
    
    return solver
    
end

#--------------------------------------------------------------------------

function pYref_ShockFlame(solver::SolverData)

    GasModel    = solver.model
    
    pv          = SolutionAtNodes(solver,GasModel,"p")
    YFv         = SolutionAtNodes(solver,GasModel,"Y_F")
    
    pref        = 0.5*(maximum(pv)+minimum(pv))
    YFref       = 0.5*(maximum(YFv)+minimum(YFv))
   
    return pref, YFref
    
end

function xsxf_ShockFlame(solver::SolverData, pref::Float64, YFref::Float64)

    GasModel    = solver.model
    
    #Pressure and YF at mesh nodes:
    x1v         = solver.mesh.NodesCoords[:,1]
    pv          = SolutionAtNodes(solver,GasModel,"p")
    YFv         = SolutionAtNodes(solver,GasModel,"Y_F")
        
    #Sort by x1 coordinate:
    sortv       = sortperm(x1v)
    x1v         = x1v[sortv]
    pv          = pv[sortv]
    YFv         = YFv[sortv]

    #=
    #Get domain limits:
    x11         = minimum(solver.mesh.NodesCoords[:,1])
    x12         = maximum(solver.mesh.NodesCoords[:,1])
    x21         = minimum(solver.mesh.NodesCoords[:,2])
    x22         = maximum(solver.mesh.NodesCoords[:,2])
    
    #Define center line:
    x1v         = sort(solver.mesh.NodesCoords[:,1])
    x2v         = fill(0.5*(x21+x22), length(x1v))
    
    #Interpolate solution:
    u_terp,     = SolutionCompute(solver.u, solver.fes, [x1v, x2v])
    v_terp      = DepVars(GasModel, solver.t, Vector{<:AMF64}([ x1v, x2v ]), 
                    Vector{<:AMF64}(u_terp), ["p", "Y_F"])
    pv          = v_terp[1][1][:]
    YFv         = v_terp[2][1][:]
    =#
    
    #Get shock and flame positions:
    xf          = NaN
    T           = findlast(YFv.>YFref)
    if !isnothing(T) && T<length(x1v)
        xf      = x1v[T] + (x1v[T+1]-x1v[T])*(YFref-YFv[T])/(YFv[T+1]-YFv[T])
    end
    #
    xs          = NaN
    T           = findlast(pv.<pref)
    if !isnothing(T) && T<length(x1v)
        xs      = x1v[T] + (x1v[T+1]-x1v[T])*(pref-pv[T])/(pv[T+1]-pv[T])
    end
        
    return xs, xf
    
end

function Mrel_ShockFlame(solver::SolverData, tv::Vector{Float64}, 
    xsv::Vector{Float64}, xfv::Vector{Float64})

    Nt          = length(tv)
    
    #Check if this is not the first time level:
    if Nt==1
        return NaN
    end
    
    #Check that flame has passed the shock:
    if xfv[Nt]<xsv[Nt]
        return NaN
    end
    
    #Compute shock speed:
    if Nt>2
        a0      = xsv[Nt]
        a1      = (xsv[Nt-1]-a0)/(tv[Nt-1]-tv[Nt])
        a2      = (xsv[Nt-2]-a0-a1*(tv[Nt-2]-tv[Nt]))/((tv[Nt-2]-tv[Nt-1])*(tv[Nt-2]*tv[Nt]))
        tv      = [0.01, 0.04, 0.10]
        xsv     = @. 2.0 - 4.0*(tv-tv[Nt]) + 8.0*(tv-tv[Nt])*(tv-tv[Nt-1])
        xsdot   = a1 + a2*(tv[Nt]-tv[Nt-1])
        display(a0)
        display(a1)
        display(a2)
        display(xsdot)
        error("Not debugged")
    else
        xsdot   = (xsv[Nt]-xsv[Nt-1])/(tv[Nt]-tv[Nt-1])
    end
    
    #Compute relative Mach number at mesh nodes:
    GasModel    = solver.model
    vx          = SolutionAtNodes(solver, GasModel, "vx")
    vy          = SolutionAtNodes(solver, GasModel, "vy")
    a           = SolutionAtNodes(solver, GasModel, "a")
    Mrel        = @tturbo @. sqrt((vx-xsdot)^2 + vy^2)/a
    
    #Get Mrel at left boundary:
    x1v         = solver.mesh.NodesCoords[:,1]
    sortv       = sortperm(x1v)
    x1v         = x1v[sortv]
    Mrel        = Mrel[sortv]
    aux         = findfirst(x1v.>0.0)
    
    return Mrel[aux]
    
end

function AddVelocity!(solver::SolverData, v0::Float64)

    u           = solver.u
    fes         = solver.fes
    nDofP       = fes.PSpace.nDof
    nSpecies    = solver.model.nSpecies
    
    #Densities stay the same.
    #Momentum-2 stays the same.
    #Momentum-1 changes according to m_i' = m_i + rho*v_0*1. Note that 1 has fine-scale term = 0:
    #Energy is incremented by 1/2*(2*m1*v0 + rho*v0^2)
    rho                         = sum(u[1:nSpecies])          
    @. u[nSpecies+3][1:nDofP]   += u[nSpecies+1][1:nDofP]*v0 + 0.5*rho[1:nDofP]*v0^2
    @. u[nSpecies+1][1:nDofP]   += rho[1:nDofP]*v0
    
    return
    
end

function AddVelocity!(u::Vector{Matrix{Float64}}, v0::Float64)

    nSpecies            = length(u)-3
    
    #Densities stay the same.
    #Momentum-2 stays the same.
    #Momentum-1 changes according to m_i' = m_i + rho*v_0*1. Note that 1 has fine-scale term = 0:
    #Energy is incremented by 1/2*(2*m1*v0 + rho*v0^2)
    rho                 = sum(u[1:nSpecies])          
    @. u[nSpecies+3]    += u[nSpecies+1]*v0 + 0.5*rho*v0^2
    @. u[nSpecies+1]    += rho*v0
    
    return
    
end

#=

#Taylored mesh:
    #
    #Generate nodes in geometric progression from hmin to hmin with nElems_shock elems:
    hmin                = hphat_min * Lc * FesOrder
    hmax                = hphat_max * Lc * FesOrder
    hv, sv, elems_ratio = GeometricProgressionGrid(hmin, hmax, nElems_shock)
    L_shockzone         = sv[nElems_shock+1] #length of shock zone
    #
    #Zone from left boundary to left boundary of shock zone:
    nElems_left         = Int(ceil((x0_shock-L_shockzone-0.0)/hmax))
    xv_left             = linspace(0.0, x0_shock-L_shockzone, nElems_left+1)
    #
    #Shock zone:
    xv_shock            = @. $vcat(x0_shock - sv[nElems_shock:-1:2],
                                    [x0_shock], 
                                    x0_shock + sv[2:nElems_shock] )
    #
    #Zone from right boundary of shock zone to right boundary:
    nElems_right        = Int(ceil((x2 - (x0_shock+L_shockzone))/hmax))
    xv_right            = linspace(x0_shock+L_shockzone, x2, nElems_right+1)
    #
    #Create mesh:
    xv_mesh             = vcat(xv_left, xv_shock, xv_right)
    mesh                = TrMesh_CreateFromGrid(xv_mesh, [0.0, y2])
    println("nElems=", mesh.nElems, ", elems_ratio=", elems_ratio)
    
=#

#=

    #Taylored mesh:
    #
    #Generate nodes in geometric progression from hmin to hmin with nElems_shock elems:
    hmin                = hphat_min * Lc * FesOrder
    hmax                = hphat_max * Lc * FesOrder
    hv, sv, elems_ratio = GeometricProgressionGrid(hmin, hmax, nElems_shock)
    #Add constant h region:
#     nElems_shock2       = Int(ceil(5*delta_shock/hmin))
    nElems_shock2       = nElems_shock
    hv                  = vcat( fill(hmin, nElems_shock2), hv )
    sv                  = vcat( 0.0, cumsum(hv) )
    L_shockzone         = sv[length(sv)] #length of shock zone
    #
    #Zone from left boundary to left boundary of shock zone:
    nElems_left         = Int(ceil((x0_shock-L_shockzone-0.0)/hmax))
    xv_left             = linspace(0.0, x0_shock-L_shockzone, nElems_left+1)
    #
    #Shock zone:
    xv_shock            = @. $vcat(x0_shock - sv[$length(sv)-1:-1:2],
                                    [x0_shock], 
                                    x0_shock + sv[2:$length(sv)-1] )
    #
    #Zone from right boundary of shock zone to right boundary:
    nElems_right        = Int(ceil((x2 - (x0_shock+L_shockzone))/hmax))
    xv_right            = linspace(x0_shock+L_shockzone, x2, nElems_right+1)
    #
    #Create mesh:
    xv_mesh             = vcat(xv_left, xv_shock, xv_right)
    mesh                = TrMesh_CreateFromGrid(xv_mesh, [0.0, y2])
    println("nElems=", mesh.nElems, ", elems_ratio=", elems_ratio)
    
=#

#=

    #Target mesh sizes:
    function hmesh_fun(x::VecOrMat{Float64})
        h_min       = hphat_min*FesOrder * Lc
        h_max       = hphat_max*FesOrder * Lc
#         hmat        = @. h_max - (h_max-h_min)*exp(-((x[1]-x0_shock)/(delta_shock))^6)
        hmat        = @. SmoothHeaviside(x-(x0_shock-5*delta_shock-delta_flame), delta_flame, h_max, h_min) + 
                        SmoothHeaviside(x-(x0_shock+5*delta_shock+delta_flame), delta_flame, 0.0, h_max-h_min)
        return hmat
    end
    #
    #Compute nodes:
    xv_mesh, nElems = GenerateNodes(0.0, x2, hmesh_fun, Deltax=0.1*hphat_max*FesOrder*Lc)
    #
    #Plot?
    if true
        x_plot          = linspace(0.0, x2, 1000)
        h_plot          = hmesh_fun(x_plot)
        xv_mesh_center  = 0.5*(xv_mesh[1:nElems]+xv_mesh[2:nElems+1])
        hv_target       = hmesh_fun(xv_mesh_center)
        hv_mesh         = diff(xv_mesh)
        figure()
#         plot(x_plot, h_plot, "xb")
        plot(xv_mesh_center, hv_target, "xb")
        plot(xv_mesh_center, hv_mesh, "r")
        title("h(x)")
        #
        figure()
        plot(xv_mesh, 0:nElems)
        title("Accumulated elements (x)")
        error("")
    end
    
    #Generate mesh:
    println("nElems=", nElems)
    if nElems>4000
        println("Too many elements")
        return
    end
    mesh                = TrMesh_CreateFromGrid(xv_mesh, [0.0, y2])
#     mesh                = Tr12Mesh_CreateFromGrid(linspace(0.0, x2, 5))

=#
