include("basic.jl")
include("QRUpdates.jl")

#flags:
#   -3: unfinished
#   -2: maximum of line searches reached
#   -1: fun! threw an exception
#   0: maximum of iterations reached
#   1: step p under tolerance
#   3: g under tolerance

Base.@kwdef mutable struct NLS_ConvHistory

    nIter       ::Int               = 0
    fEvals      ::Int               = 0
    pnorms      ::Vector{Float64}   = zeros(0)
    gnorms      ::Vector{Float64}   = zeros(0)
    flag        ::Int               = -3
    
end

#Function wrapper for NonlinearSolvers.jl
const FW_NLS        = FunctionWrapper{ 
                        Int, 
                        Tuple{  Vector{Float64}, 
                                Vector{Float64}} }
                            
const FW_NLS_norm   = FunctionWrapper{
                        Float64,
                        Tuple{  Vector{Float64} } }
                        
#Function to display info:
function Anderson_Display(Display::String, ch::NLS_ConvHistory, nSigma::Int, xnorm::Float64, pnorm::Float64, 
    g0norm::Float64, gnorm::Float64, CPUtime::Float64)

    lcDisplay   = lowercase(Display)
    if lcDisplay=="none"
        return
    end
    
    nIter       = ch.nIter
    fEvals      = ch.fEvals
    iter_info   = string("nIter=", nIter, ", fEvals=", fEvals, ", nSigma=", nSigma, 
                    ", |x|=", sprintf1("%.2e", xnorm), ", |p|=", sprintf1("%.2e", pnorm), 
                    ", |g0|=", sprintf1("%.2e", g0norm), ", |g|=", sprintf1("%.2e", gnorm), 
                    ", CPU time=", sprintf1("%.2e", CPUtime), " sec.", 
                    "\n") 
    if ch.flag==-3
        #Iteration in progress:
        if any(lcDisplay.==["iter"])
            printstyled(iter_info, color=:white) 
        end
    elseif ch.flag==-2
        #Max of line searches
        if any(lcDisplay.==["notify", "final", "iter"])
            printstyled("Maximum number of line searches reached; ", iter_info, color=:yellow)
        end
    elseif ch.flag==-1
        #fun! evaluation failed:
        if any(lcDisplay.==["notify", "final", "iter"])
            printstyled("Function evaluation failed; ", iter_info, color=:yellow)
        end
    elseif ch.flag==0
        #Max of iterations reached
        if any(lcDisplay.==["notify", "final", "iter"])
            printstyled("Maximum number of iterations reached; ", iter_info, color=:yellow)
        end
    elseif ch.flag==1
        if any(lcDisplay.==["final", "iter"])
            printstyled("Step p under tolerance; ", iter_info, color=:cyan)
        end
    elseif ch.flag==2
        if any(lcDisplay.==["final", "iter"])
            printstyled("Residual g under tolerance; ", iter_info, color=:cyan)
        end
    end
    
    return
    
end

function NLS_ch_update!(ch::NLS_ConvHistory, history::Bool, pnorm::Float64, gnorm::Float64)

    if history
        ch.pnorms   = vcat(ch.pnorms, pnorm)
        ch.gnorms   = vcat(ch.gnorms, gnorm)
    end
    
    return
    
end
    
"
    Anderson(fun!, x0)
    
Anderson method (written iin multisecant form) to solve g(x)=0. fun! is of the form
    flag=fun!(x::Vector{Float64}, g::Vector{Float64})
i.e., receives vector x, and overwrites (preconditioned) residual g. 
The initial condition ffor g is saved iin g.
Also, returns flag>0 iff fun! found no errors, flag<=0 otherwise.

In particular, we apply Anderson's method to the quasi-Newton iteration
    x   = x - g(x).
The residual g(x) should be preconditioned iin such a way that 
    dg/dx ~ I
    
-fun!: the ffunction above

-x0: Initial guess.

-options:

    --memory[100]: maximum of solutions considered

    --RelTolX[0e-8], AbsTolX[0e-8]: the method stops when norm(Delta x) < norm(x)*RelTolX + AbsTolX

    --RelTolG[0e-8], AbsTolG[1e-8]: the method stops when norm(g) < norm(g0)*RelTolG + AbsTolG
    
    --MaxIter[length(x0)]: maximum of iterations.

    --Restart[MaxIter+1]: number of iterations after which the method is restarted.

    --Display['notify']: verbosity. Other options are 'none', 'iter', 'final'.

    --history[false]: log convergence history
    
    --sigma_min[1e-10]: drop tolerance after SVD decomposition
    
    --NormFun[norm(x)/sqrt(length(x))]: FunctionWrapper that receives vector x and returns the norm of x.

Output:

-x: solution.

-ch: convergence history. See NLS_ConvHistory

"
function Anderson(fun!::FW_NLS, x0::GenVector{Float64};
    memory::Int=100, UpdateType::Int=2, 
    RelTolX::Float64=0e-6, AbsTolX::Float64=0e-6,
    RelTolG::Float64=0e-6, AbsTolG::Float64=1e-8, 
    MaxIter::Int=length(x0), Restart::Int=MaxIter+1, 
    history::Bool=false, Display::String="notify",
    sigma_min::Float64=1e-10,
    NormFun::FW_NLS_norm=FW_NLS_norm((x)->norm(x)/sqrt(length(x))))
#     NormFun::FW_NLS_norm=FW_NLS_norm((x)->norm(x)))
    
    #-----------------------------------------------------------------------------
    #ALLOCATE VARIABLES:
    
    #Call new method for TypeII:
    if UpdateType==2
        return AndersonII(fun!, x0, memory=memory, RelTolX=RelTolX, AbsTolX=AbsTolX, 
            RelTolG=RelTolG, AbsTolG=AbsTolG, MaxIter=MaxIter, Restart=Restart, 
            history=history, Display=Display, sigma_min=sigma_min, 
            NormFun=NormFun)
    end
    
    t_start         = time()
    
    #PROFILE:
    t_startup       = 0.0
    t_residual      = 0.0
    t_SVD           = 0.0
    t_Matrices      = 0.0
    
    #Initialize variables:
    Nx              = size(x0,1)
    Iter2Restart    = Restart
    ch              = NLS_ConvHistory()
    
    #Iteration 0:
    t_ini           = time()
    xn              = copy(x0)
    gn              = zeros(Nx)
    FunFlag         = fun!(xn, gn)
    pn              = @mlv -gn         #Tentative Delta x
    t_residual      += time()-t_ini
    
    #Compute norms:
    xnorm           = NormFun(xn)
    pnorm           = NormFun(pn)
    gnorm           = NormFun(gn)
    gnorm0          = gnorm
    
    #Update convergence history:
    ch.fEvals       += 1
    function _NLS_ch_update!()
        return NLS_ch_update!(ch, history, pnorm, gnorm)
    end
    _NLS_ch_update!()
    
    #Display function:
    nSigma          = 0     #number of nonzero singular values     
    function _NLS_Display()
        return Anderson_Display(Display, ch, nSigma, xnorm, pnorm, gnorm0, gnorm, time()-t_start)
    end
    
    #Leave immediatly if function evaluation failed:
    if FunFlag<=0
        ch.flag     = -1
        _NLS_Display()
        return xn, ch
    end
    
    #Initialize matrices X (contain Deltax's) and G (contain Deltag's):
    t_ini           = time()
    Xm              = zeros(Nx, memory)
    Gm              = zeros(Nx, memory)
    XGcols          = 0
    t_startup       += time()-t_ini
    
    #NOTE: At the end of each iteration k, the variables xn, fn, gn, pn, the corresponding norms
    #X and G have been computed.
    
    #Allocate next iteration:
    xnp1            = zeros(Nx)
    gnp1            = zeros(Nx)
  
#     println("Inicio: ", time()-t_start)
    
    #Iterate:
    while true

        #Display iter info:
        _NLS_Display()
        
        #Exit:
        if pnorm <= RelTolX*xnorm+AbsTolX
            ch.flag     = 1
            break
        elseif gnorm <= RelTolG*gnorm0+AbsTolG
            ch.flag     = 2
            break
        elseif ch.nIter==MaxIter
            ch.flag     = 0
            break
        end
        
        #Next iter:
        ch.nIter        += 1
        Iter2Restart    -= 1
        
        #Find next x:
        t_ini           = time()
        @mlv xnp1       = xn + pn   
        @mlv gnp1       = gn        #Initial condition for gnp1:
        FunFlag         = fun!(xnp1, gnp1)
        ch.fEvals       += 1
        if FunFlag<=0
            ch.flag     = -1
            break
        end
        t_residual      += time()-t_ini
        #(Line search should be done here)
        
#         println("Funcion: ", time()-t_start)
            
        #Update matrices X and F:
        t_ini           = time()
        if Iter2Restart==0 || memory==0
        
            #Reset X ans F:
            @mlv Xm         = 0.0
            @mlv Gm         = 0.0
            XGcols          = 0
            
            Iter2Restart    = Restart
            
        else 
        
            #Move columns:
            for jj=min(XGcols,memory-1):-1:1
                BLAS.copy!(view(Xm,:,jj+1), view(Xm,:,jj))
                BLAS.copy!(view(Gm,:,jj+1), view(Gm,:,jj))
            end
            
            #New columns:
            @mlv Gm[:,1]    = gnp1-gn
            @mlv Xm[:,1]    = xnp1-xn
            
            #Normalize new columns:
            Deltag_norm_inv     = 1.0/(norm(view(Gm,:,1))+1e-14)
#             Deltag_norm_inv     = 1.0/(norm(view(Gm,:,1),1)+1e-32)
#             Deltag_norm_inv     = 1.0
            BLAS.scal!(Deltag_norm_inv, view(Gm,:,1))
            BLAS.scal!(Deltag_norm_inv, view(Xm,:,1))
            
            #Update number of current memory:
            XGcols          = min(memory, XGcols+1)
            
        end
        t_Matrices      += time()-t_ini
        
#         println("XG: ", time()-t_start)
        
        #Update variables:
        @mlv xn         = xnp1
        @mlv gn         = gnp1
        
        #Next step. Apply multisecant formula:
        #   pn          = -g^n - X*gamma + G*gamma,
        #with 
        #   gamma       = (X^T G)^{-1} X^T g^n  [type-I]
        #   gamma       = (G^T G)^{-1} G^T g^n  [type-II]
        if UpdateType==1
            t_ini               = time()
            Cm_SVD              = svd(transpose(view(Xm,:,1:XGcols))*view(Gm,:,1:XGcols)) #TODO: Optimize Xm^T*Gm
            t_SVD               += time()-t_ini
            Sinv                = Cm_SVD.S
            t_ini               = time()
            deg_bool            = Sinv.<sigma_min
            Sinv[deg_bool]      .= 0.0
            Sinv[.!deg_bool]    .= 1.0./Sinv[.!deg_bool]
            gammav              = Cm_SVD.V*(Sinv.*(transpose(Cm_SVD.U)*(transpose(view(Xm,:,1:XGcols))*gn)))
            BLAS.axpby!(-1.0, gn, 0.0, pn)
            BLAS.gemv!('N', -1.0, view(Xm,:,1:XGcols), gammav, 1.0, pn)
            BLAS.gemv!('N', 1.0, view(Gm,:,1:XGcols), gammav, 1.0, pn)
            nSigma              = sum(.!deg_bool)
            t_Matrices      += time()-t_ini
        elseif UpdateType==2
            t_ini               = time()
            Gm_SVD              = svd(view(Gm,:,1:XGcols))
            t_SVD               += time()-t_ini
            Sinv                = Gm_SVD.S
            t_ini               = time()
            deg_bool            = Sinv.<sigma_min
            Sinv[deg_bool]      .= 0.0
            Sinv[.!deg_bool]    .= 1.0./Sinv[.!deg_bool]
            gammav              = Gm_SVD.V*(Sinv.*(transpose(Gm_SVD.U)*gn))
            BLAS.axpby!(-1.0, gn, 0.0, pn)
            BLAS.gemv!('N', -1.0, view(Xm,:,1:XGcols), gammav, 1.0, pn)
            BLAS.gemv!('N', 1.0, view(Gm,:,1:XGcols), gammav, 1.0, pn)
            nSigma              = sum(.!deg_bool)
            t_Matrices      += time()-t_ini
        else
            error("UpdateType must be 1 or 2. Current value is $(UpdateType).")
        end
                
        #Update norms:
        xnorm           = NormFun(xn)
        pnorm           = NormFun(pn)
        gnorm           = NormFun(gn)
        _NLS_ch_update!()
        
    end
    
    #PROFILE:
#     display(t_startup)
#     display(t_residual)
#     display(t_SVD)
#     display(t_Matrices)
    
    _NLS_Display()
    
    return xn, ch

end

function AndersonII(fun!::FW_NLS, x0::GenVector{Float64};
    memory::Int=100, 
    RelTolX::Float64=0e-6, AbsTolX::Float64=0e-6,
    RelTolG::Float64=0e-6, AbsTolG::Float64=1e-8, 
    MaxIter::Int=length(x0), Restart::Int=MaxIter+1, 
    history::Bool=false, Display::String="notify",
    sigma_min::Float64=1e-10,
    NormFun::FW_NLS_norm=FW_NLS_norm((x)->norm(x)/sqrt(length(x))))
    
    #-----------------------------------------------------------------------------
    #ALLOCATE VARIABLES:
    
    t_start         = time()
    
    #PROFILE:
    t_startup       = 0.0
    t_residual      = 0.0
    t_SVD           = 0.0
    t_Matrices      = 0.0
    
    #Initialize variables:
    Nx              = size(x0,1)
    Iter2Restart    = Restart
    ch              = NLS_ConvHistory()
    
    #Iteration 0:
    t_ini           = time()
    xn              = copy(x0)
    gn              = zeros(Nx)
    FunFlag         = fun!(xn, gn)
    pn              = @mlv -gn         #Tentative Delta x
    t_residual      += time()-t_ini
    
    #Compute norms:
    xnorm           = NormFun(xn)
    pnorm           = NormFun(pn)
    gnorm           = NormFun(gn)
    gnorm0          = gnorm
    
    #Update convergence history:
    ch.fEvals       += 1
    function _NLS_ch_update!()
        return NLS_ch_update!(ch, history, pnorm, gnorm)
    end
    _NLS_ch_update!()
    
    #Display function:
    nSigma          = 0     #number of nonzero singular values     
    function _NLS_Display()
        return Anderson_Display(Display, ch, nSigma, xnorm, pnorm, gnorm0, gnorm, time()-t_start)
    end
    
    #Leave immediatly if function evaluation failed:
    if FunFlag<=0
        ch.flag     = -1
        _NLS_Display()
        return xn, ch
    end
    
    #Initialize matrices X (contain Deltax's) and G (contain Deltag's):
    t_ini           = time()
    Xm              = zeros(Nx, memory)
    Gm              = zeros(Nx, memory)
    Gm_Q            = zeros(Nx, memory)
    Gm_R            = zeros(memory, memory)
    gammav          = zeros(memory)
    XGcols          = 0
    t_startup       += time()-t_ini
    
    #NOTE: At the end of each iteration k, the variables xn, fn, gn, pn, the corresponding norms
    #X and G have been computed.
    
    #Allocate next iteration:
    xnp1            = zeros(Nx)
    gnp1            = zeros(Nx)
  
#     println("Inicio: ", time()-t_start)
    
    #Iterate:
    while true

        #Display iter info:
        _NLS_Display()
        
        #Exit:
        if pnorm <= RelTolX*xnorm+AbsTolX
            ch.flag     = 1
            break
        elseif gnorm <= RelTolG*gnorm0+AbsTolG
            ch.flag     = 2
            break
        elseif ch.nIter==MaxIter
            ch.flag     = 0
            break
        end
        
        #Next iter:
        ch.nIter        += 1
        Iter2Restart    -= 1
        
        #Find next x:
        t_ini           = time()
        @mlv xnp1       = xn + pn   
        @mlv gnp1       = gn        #Initial condition for gnp1:
        FunFlag         = fun!(xnp1, gnp1)
        ch.fEvals       += 1
        if FunFlag<=0
            ch.flag     = -1
            break
        end
        t_residual      += time()-t_ini
        #(Line search should be done here)
        
#         println("Funcion: ", time()-t_start)
            
        #Update matrices X and F:
        t_ini           = time()
        if Iter2Restart==0 || memory==0
        
            #Reset X ans F:
            BLAS.scal!(0.0, Xm)
            BLAS.scal!(0.0, Gm)
            BLAS.scal!(0.0, Gm_Q)
            BLAS.scal!(0.0, Gm_R)
            XGcols          = 0
            
            #Reset counter:
            Iter2Restart    = Restart
            
        else 
        
            #Move columns to the right:
            for jj=min(XGcols,memory-1):-1:1
                BLAS.copy!(view(Xm,:,jj+1), view(Xm,:,jj))
                BLAS.copy!(view(Gm,:,jj+1), view(Gm,:,jj))
            end
            
            #New columns:
            @mlv Gm[:,1]    = gnp1-gn
            @mlv Xm[:,1]    = xnp1-xn
            Deltag_norm_inv = 1.0/(norm(view(Gm,:,1))+1e-14)
#             Deltag_norm_inv = 1.0/(norm(view(Gm,:,1),1)+1e-32)
            BLAS.scal!(Deltag_norm_inv, view(Gm,:,1))
            BLAS.scal!(Deltag_norm_inv, view(Xm,:,1))

            #Update number of current memory:
            XGcols          = min(memory, XGcols+1)
            XGcols_range    = 1:XGcols
            
            #Update QR factorization of G:
            QR_AddColumn!(view(Gm_Q,:,XGcols_range), view(Gm_R,XGcols_range,XGcols_range), 
                view(Gm,:,1), 1)
            
            #Delete columns if necessary:
            redundant_col   = 0
            @inbounds for ii in XGcols_range
                if abs(Gm_R[ii,ii])<sigma_min
                    redundant_col   = ii
                    break
                    #There is only one redundant column. If we add a column to G,
                    #then the new dimension of Col(G) must be larger or equal than the 
                    #previous one. Hence, if we add one vector, either we do not have to 
                    #remove any vector from the basis or we have to remove only one.
                end
            end
            if redundant_col>0
                #Update QR factorization:
                QR_DeleteColumn!(view(Gm_Q,:,XGcols_range), view(Gm_R,XGcols_range,XGcols_range), 
                    redundant_col)
                #Move columns to the right:
                for jj=redundant_col:XGcols-1
                    BLAS.copy!(view(Xm,:,jj), view(Xm,:,jj+1))
                    BLAS.copy!(view(Gm,:,jj), view(Gm,:,jj+1))
                end
                BLAS.scal!(0.0, view(Xm, :, XGcols))
                BLAS.scal!(0.0, view(Gm, :, XGcols))
                #Update number of secant conditions:
                XGcols      -= 1
            end
                        
        end
        t_Matrices      += time()-t_ini
        
#         println("XG: ", time()-t_start)
        
        #Update variables:
        @mlv xn         = xnp1
        @mlv gn         = gnp1
        
        #Next step. Apply multisecant formula:
        #   pn          = -g^n - X*gamma + G*gamma,
        #with 
        #   gamma       = (G^T G)^{-1} G^T g^n  [type-II]
        t_ini               = time()
        XGcols_range        = 1:XGcols
        QR_ldiv!(view(gammav,XGcols_range), view(Gm_Q,:,XGcols_range), 
            view(Gm_R,XGcols_range,XGcols_range), gn)
        BLAS.axpby!(-1.0, gn, 0.0, pn)
        BLAS.gemv!('N', -1.0, view(Xm,:,XGcols_range), view(gammav,XGcols_range), 1.0, pn)
        BLAS.gemv!('N', 1.0, view(Gm,:,XGcols_range), view(gammav,XGcols_range), 1.0, pn)
        nSigma              = XGcols
        t_Matrices          += time()-t_ini
                
        #Update norms:
        xnorm           = NormFun(xn)
        pnorm           = NormFun(pn)
        gnorm           = NormFun(gn)
        _NLS_ch_update!()
        
    end
    
    #PROFILE:
#     display(t_startup)
#     display(t_residual)
#     display(t_SVD)
#     display(t_Matrices)
    
    _NLS_Display()
    
    return xn, ch

end

"
    NLS_gmres(fun!, x0)
    
GMRES method to solve a linear equation of the form g(x)=0. fun! is of the form
    flag=fun!(x::Vector{Float64}, g::Vector{Float64})
i.e., receives vector x, and overwrites (preconditioned) residual g. The initial condition ffor 
computing g is saved iin g. Also, returns flag>0 iff fun! found no errors, flag<=0 
otherwise.

In particular, we apply an acceleration method to the quasi-Newton iteration
    x   = x - g(x).

-fun!: the ffunction above

-x0: Initial guess.

-options:

    --memory[100]: maximum of solutions considered

    --RelTolX[0e-8], AbsTolX[0e-8]: the method stops when norm(Delta x) < norm(x)*RelTolX + AbsTolX

    --RelTolG[0e-8], AbsTolG[1e-8]: the method stops when norm(g) < norm(g0)*RelTolG + AbsTolG
    
    --MaxIter[length(x0)]: maximum of iterations.

    --Restart[MaxIter+1]: number of iterations after which the method is restarted.

    --Display['notify']: verbosity. Other options are 'none', 'iter', 'final'.

    --history[false]: log convergence history
    
    --sigma_min[1e-10]: drop tolerance after SVD decomposition
    
    --NormFun[norm(x)/sqrt(length(x)): FunctionWrapper that receives vector x and returns the norm of x.

Output:

-x: solution.

-ch: convergence history. See NLS_ConvHistory

"
function NLS_gmres(fun!::FW_NLS, x0::GenVector{Float64};
    memory::Int=100, 
    RelTolX::Float64=0e-6, AbsTolX::Float64=0e-6,
    RelTolG::Float64=0e-6, AbsTolG::Float64=1e-8, 
    MaxIter::Int=length(x0), Restart::Int=MaxIter+1, 
    history::Bool=false, Display::String="notify",
    sigma_min::Float64=1e-10,
    NormFun::FW_NLS_norm=FW_NLS_norm((x)->norm(x)/sqrt(length(x))))
    
    #-----------------------------------------------------------------------------
    #ALLOCATE VARIABLES:
    
    t_start         = time()
    
    #PROFILE:
    t_startup       = 0.0
    t_residual      = 0.0
    t_SVD           = 0.0
    t_Matrices      = 0.0
    
    #Initialize variables:
    Nx              = size(x0,1)
    Iter2Restart    = Restart
    ch              = NLS_ConvHistory()
    
    #Iteration 0:
    t_ini           = time()
    xn              = copy(x0)
    gn              = zeros(Nx)
    FunFlag         = fun!(xn, gn)
    pn              = fill(Inf, Nx)
    t_residual      += time()-t_ini
    
    #Compute norms:
    xnorm           = NormFun(xn)
    pnorm           = NormFun(pn)
    gnorm           = NormFun(gn)
    gnorm0          = gnorm
    
    #Update convergence history:
    ch.fEvals       += 1
    function _NLS_ch_update!()
        return NLS_ch_update!(ch, history, pnorm, gnorm)
    end
    _NLS_ch_update!()
    
    #Display function:
    nSigma          = 0     #number of nonzero singular values     
    function _NLS_Display()
        return Anderson_Display(Display, ch, nSigma, xnorm, pnorm, gnorm0, gnorm, time()-t_start)
    end
    
    #Leave immediatly if function evaluation failed:
    if FunFlag<=0
        ch.flag     = -1
        _NLS_Display()
        return xn, ch
    end
    
    #Initialize matrices X (contain Deltax's) and G (contain Deltag's):
    t_ini           = time()
    Xm              = zeros(Nx, memory)
    Gm              = zeros(Nx, memory)
    Gm_Q            = zeros(Nx, memory)
    Gm_R            = zeros(memory, memory)
    gammav          = zeros(memory)
    XGcols          = 0
    
    #NOTE: At the end of each iteration k, the variables xn, fn, gn, pn, the corresponding norms
    #X and G have been computed.
    
    #Allocate next iteration:
    xnp1            = zeros(Nx)
    gnp1            = zeros(Nx)
    t_startup       += time()-t_ini
    
    #Iterate:
    while true

        #Display iter info:
        _NLS_Display()
        
        #Exit:
        if pnorm <= RelTolX*xnorm+AbsTolX
            ch.flag     = 1
            break
        elseif gnorm <= RelTolG*gnorm0+AbsTolG
            ch.flag     = 2
#             println("t_residual= ", t_residual)
#             println("t_SVD= ", t_SVD)
#             println("t_Matrices= ", t_Matrices)
            break
        elseif ch.nIter==MaxIter
            ch.flag     = 0
            break
        end
        
        #Next iter:
        ch.nIter        += 1
        Iter2Restart    -= 1
        
        #Test fixed point iteration. Save results temporarily in _np1:
        t_ini           = time()
        @mlv xnp1       = xn - gn
        @mlv gnp1       = gn    #Initial condition for g_np1
        FunFlag         = fun!(xnp1, gnp1)
        ch.fEvals       += 1
        if FunFlag<=0
            ch.flag     = -1
            break
        end
        t_residual      += time()-t_ini
        
        #Reset/move colums in X and F:
        t_ini           = time()
        if Iter2Restart==0
        
            #Reset X ans F:
            @mlv Xm         = 0.0
            @mlv Gm         = 0.0
            XGcols          = 0
            
            Iter2Restart    = Restart
            
        else 
        
            for jj=min(XGcols,memory-1):-1:1
                BLAS.copy!(view(Xm,:,jj+1), view(Xm,:,jj))
                BLAS.copy!(view(Gm,:,jj+1), view(Gm,:,jj))
            end
            
        end
        
        #New columns:
        @mlv Gm[:,1]    = gnp1-gn
        @mlv Xm[:,1]    = xnp1-xn
        Deltag_norm_inv = 1.0/(norm(view(Gm,:,1),1)+1e-16)
        BLAS.scal!(Deltag_norm_inv, view(Gm,:,1))
        BLAS.scal!(Deltag_norm_inv, view(Xm,:,1))
        
        #Update number of current memory:
        XGcols          = min(memory, XGcols+1)
        XGcols_range    = 1:XGcols
        
        #Update QR factorization of G:
        QR_AddColumn!(view(Gm_Q,:,XGcols_range), view(Gm_R,XGcols_range,XGcols_range), 
            view(Gm,:,1), 1)
            
        #Delete columns if necessary:
        redundant_col   = 0
        @inbounds for ii in XGcols_range
            if abs(Gm_R[ii,ii])<sigma_min
                redundant_col   = ii
                break
                #There is only one redundant column. If we add a column to G,
                #then the new dimension of Col(G) must be larger or equal than the 
                #previous one. Hence, if we add one vector, either we do not have to 
                #remove any vector from the basis or we have to remove only one.
            end
        end
        if redundant_col>0
            #Update QR factorization:
            QR_DeleteColumn!(view(Gm_Q,:,XGcols_range), view(Gm_R,XGcols_range,XGcols_range), 
                redundant_col)
            #Move columns to the right:
            for jj=redundant_col:XGcols-1
                BLAS.copy!(view(Xm,:,jj), view(Xm,:,jj+1))
                BLAS.copy!(view(Gm,:,jj), view(Gm,:,jj+1))
            end
            BLAS.scal!(0.0, view(Xm, :, XGcols))
            BLAS.scal!(0.0, view(Gm, :, XGcols))
            #Update number of secant conditions:
            XGcols      -= 1
        end
        t_Matrices      += time()-t_ini
        
        #Choose x_np1 such that g_np1 is minimized:
        t_ini               = time()
        XGcols_range        = 1:XGcols
        QR_ldiv!(view(gammav,XGcols_range), view(Gm_Q,:,XGcols_range), 
            view(Gm_R,XGcols_range,XGcols_range), gn)
        BLAS.gemv!('N', -1.0, view(Xm,:,XGcols_range), view(gammav,XGcols_range), 0.0, pn)
        BLAS.axpby!(1.0, pn, 1.0, xn)
        BLAS.gemv!('N', -1.0, view(Gm,:,XGcols_range), view(gammav,XGcols_range), 1.0, gn)
        nSigma              = XGcols
        t_Matrices          += time()-t_ini
        
        #Update norms:
        xnorm           = NormFun(xn)
        pnorm           = NormFun(pn)
        gnorm           = NormFun(gn)
        _NLS_ch_update!()
        
    end
    
    #PROFILE:
#     display(t_startup)
#     display(t_residual)
#     display(t_SVD)
#     display(t_Matrices)
    
    _NLS_Display()
    
    return xn, ch

end


function NLS_gmres_old(fun!::FW_NLS, x0::GenVector{Float64};
    memory::Int=100, 
    RelTolX::Float64=0e-6, AbsTolX::Float64=0e-6,
    RelTolG::Float64=0e-6, AbsTolG::Float64=1e-8, 
    MaxIter::Int=length(x0), Restart::Int=MaxIter+1, 
    history::Bool=false, Display::String="notify",
    sigma_min::Float64=1e-10,
    NormFun::FW_NLS_norm=FW_NLS_norm((x)->norm(x)/sqrt(length(x))))
    
    #-----------------------------------------------------------------------------
    #ALLOCATE VARIABLES:
    
#     @warn "Display"
#     Display         = "iter"
    
    t_start         = time()
    
    #PROFILE:
    t_startup       = 0.0
    t_residual      = 0.0
    t_SVD           = 0.0
    t_Matrices      = 0.0
    
    #Initialize variables:
    Nx              = size(x0,1)
    Iter2Restart    = Restart
    ch              = NLS_ConvHistory()
    
    #Iteration 0:
    t_ini           = time()
    xn              = copy(x0)
    gn              = zeros(Nx)
    FunFlag         = fun!(xn, gn)
    pn              = fill(Inf, Nx)
    t_residual      += time()-t_ini
    
    #Compute norms:
    xnorm           = NormFun(xn)
    pnorm           = NormFun(pn)
    gnorm           = NormFun(gn)
    gnorm0          = gnorm
    
    #Update convergence history:
    ch.fEvals       += 1
    function _NLS_ch_update!()
        return NLS_ch_update!(ch, history, pnorm, gnorm)
    end
    _NLS_ch_update!()
    
    #Display function:
    nSigma          = 0     #number of nonzero singular values     
    function _NLS_Display()
        return Anderson_Display(Display, ch, nSigma, xnorm, pnorm, gnorm0, gnorm, time()-t_start)
    end
    
    #Leave immediatly if function evaluation failed:
    if FunFlag<=0
        ch.flag     = -1
        _NLS_Display()
        return xn, ch
    end
    
    #Initialize matrices X (contain Deltax's) and G (contain Deltag's):
    t_ini           = time()
    Xm              = zeros(Nx, memory)
    Gm              = zeros(Nx, memory)
    XGcols          = 0
    
    #NOTE: At the end of each iteration k, the variables xn, fn, gn, pn, the corresponding norms
    #X and G have been computed.
    
    #Allocate next iteration:
    xnp1            = zeros(Nx)
    gnp1            = zeros(Nx)
    t_startup       += time()-t_ini
    
    #Iterate:
    while true

        #Display iter info:
        _NLS_Display()
        
        #Exit:
        if pnorm <= RelTolX*xnorm+AbsTolX
            ch.flag     = 1
            break
        elseif gnorm <= RelTolG*gnorm0+AbsTolG
            ch.flag     = 2
#             println("t_residual= ", t_residual)
#             println("t_SVD= ", t_SVD)
#             println("t_Matrices= ", t_Matrices)
            break
        elseif ch.nIter==MaxIter
            ch.flag     = 0
            break
        end
        
        #Next iter:
        ch.nIter        += 1
        Iter2Restart    -= 1
        
        #Test fixed point iteration. Save results temporarily in _np1:
        t_ini           = time()
        @mlv xnp1       = xn - gn
        @mlv gnp1       = gn    #Initial condition for g_np1
        FunFlag         = fun!(xnp1, gnp1)
        ch.fEvals       += 1
        if FunFlag<=0
            ch.flag     = -1
            break
        end
        t_residual      += time()-t_ini
        
        #Update matrices X and F:
        t_ini           = time()
        if Iter2Restart==0
        
            #Reset X ans F:
            @mlv Xm         = 0.0
            @mlv Gm         = 0.0
            XGcols          = 0
            
            Iter2Restart    = Restart
            
        else 
        
            for jj=min(XGcols,memory-1):-1:1
                BLAS.copy!(view(Xm,:,jj+1), view(Xm,:,jj))
                BLAS.copy!(view(Gm,:,jj+1), view(Gm,:,jj))
            end
            
        end
        @mlv Gm[:,1]    = gnp1-gn
        @mlv Xm[:,1]    = xnp1-xn
#         Deltag_norm_inv     = 1.0/(NormFun(view(Gm,:,1))+1e-20)
#         Deltag_norm_inv     = 1.0
        Deltag_norm_inv     = 1.0/(norm(view(Gm,:,1),1)+1e-16)
        BLAS.scal!(Deltag_norm_inv, view(Gm,:,1))
        BLAS.scal!(Deltag_norm_inv, view(Xm,:,1))
        XGcols          = min(memory, XGcols+1)
        t_Matrices      += time()-t_ini
        
        #Choose x_np1 such that g_np1 is minimized:
        t_ini               = time()
        Gm_SVD              = svd(view(Gm,:,1:XGcols))
        Sinv                = Gm_SVD.S
        t_SVD               += time()-t_ini
        t_ini               = time()
        deg_bool            = Sinv.<sigma_min
        Sinv[deg_bool]      .= 0.0
        Sinv[.!deg_bool]    .= 1.0./Sinv[.!deg_bool]
        gammav              = Gm_SVD.V*(Sinv.*(transpose(Gm_SVD.U)*gn))
        BLAS.gemv!('N', -1.0, view(Xm,:,1:XGcols), gammav, 0.0, pn)
        BLAS.axpby!(1.0, pn, 1.0, xn)
        BLAS.gemv!('N', -1.0, view(Gm,:,1:XGcols), gammav, 1.0, gn)
        nSigma              = sum(.!deg_bool)
        t_Matrices          += time()-t_ini
        
        #Update norms:
        xnorm           = NormFun(xn)
        pnorm           = NormFun(pn)
        gnorm           = NormFun(gn)
        _NLS_ch_update!()
        
    end
    
    #PROFILE:
#     display(t_startup)
#     display(t_residual)
#     display(t_SVD)
#     display(t_Matrices)
    
    _NLS_Display()
    
    return xn, ch

end
