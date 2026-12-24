function Steady_State_Solve!(solver::SolverData;
    AndersonUpdateType::Int=2, AndersonMemory::Int=400, PrecondType::String="L", 
    uv_exact::Vector{Float64}=fill(NaN, length(solver.uv)))

    println()
    t_start                 = time()

    #flag=1: solver succeeded.
    ConvFlag                = 0

    #Compute residual f(u0)=0 and Jacobian J(u0) evaluated at the initial condition u0:
    fres                    = zeros(solver.nVars*solver.fes.nDof)
    t_ini                   = time()
    println("Computing Jacobian")
    flag, Deltat_CFL        = RhsFun!(solver, 0.0, solver.uv , true, fres, solver.Jm)
    solver.tJm              += time()-t_ini
    printstyled("Jacobian computed in ", time()-t_ini, " seconds, nnz=",
                solver.Jm.colptr[solver.Jm.n+1], " \n", color=:cyan)
    
    #Instead of solving F_i(u) = 0, which does not have an exact solution to the 
    #space discretization errors, we solve F_i(u) - F_i(u_ex) = 0, with u_ex the 
    #exact semi-discrete solution.
    fRef                    = zeros(solver.nVars*solver.fes.nDof)
    if ~any(isnan.(uv_exact))
        flag,               = RhsFun!(solver, 0.0, uv_exact , false, fRef, solver.Jm)
    end
    
    #Setting up linear system matrix A=J(u0)
    println("Setting up linear system")
    t_ini                   = time()
    BLAS.axpby!(1.0, solver.Jm.nzval, 0.0, solver.Am.nzval)
    if PrecondType!="UpdatedL"
        LinearSystem!(solver.Am_LS.LS)
    end
    solver.tSCILU           += time()-t_ini
    printstyled("Linear system set up in ", time()-t_ini, " seconds \n", color=:cyan)
    
    #LS tolerances:
    RelTol                  = 1e-3
    AbsTol                  = 1e-12
    
    #Define left preconditioned residual gres(u_g)=gres(u)=0, u=u_g:
    function LQNResidual!(u_hat::Vector{Float64}, gres::Vector{Float64})

        #f(u_g)=0, u=u_g:
        flag, Deltat_CFL        = RhsFun!(solver, 0.0, u_hat , false, fres, solver.Jm)
        if flag<=0
            return -1
        end
        @. fres                 -= fRef
        
        #Compute preconditioned residual gres(u_g)=A\fres(u_g), u=u_g:
        LSOutput                = LS_solve!(solver.Am_LS.LS, gres, fres, 
                                            RelTol=RelTol, AbsTol=AbsTol,
                                            Display="notify", MaxIter=solver.LS_iters_max)
        flag                    = LSOutput[1]

        #Save errors:
        Deltau                  = u_hat - uv_exact
        push!(errs, norm(Deltau)/sqrt(length(u_hat)))
        MDeltau                 = MuProduct(solver.MII, Deltau, solver.nVars)
        errX                    = sqrt( dot(Deltau, MDeltau) / solver.Omega )
        push!(errsX, errX)
        push!(fnorms, norm(fres)/sqrt(length(fres)))          
        
        return flag

    end
    
    #Define updated left preconditioned residual gres(u_g)=gres(u)=0, u=u_g:
    ItersToUpdate           = 0
    DeltaIterUpdate         = 1
    function UpdatedLQNResidual!(u_hat::Vector{Float64}, gres::Vector{Float64})

        #f(u_g)=0, u=u_g:
        flag, Deltat_CFL        = RhsFun!(solver, 0.0, u_hat, ItersToUpdate==0, fres, solver.Jm)
        if flag<=0
            return -1
        end
        @. fres                 -= fRef
        
        #Set up linear system:
        if ItersToUpdate==0
            BLAS.axpby!(1.0/lambda, solver.Jm.nzval, 0.0, solver.Am.nzval)
            BLAS.axpby!(-1.0/tau, solver.Mm.nzval, 1.0, solver.Am.nzval)
            LinearSystem!(solver.Am_LS.LS)
            ItersToUpdate       = DeltaIterUpdate
        end
        
        #Compute preconditioned residual gres(u_g)=A\fres(u_g), u=u_g:
        LSOutput                = LS_solve!(solver.Am_LS.LS, gres, fres, 
                                            RelTol=RelTol, AbsTol=AbsTol,
                                            Display="final", MaxIter=solver.LS_iters_max)
        flag                    = LSOutput[1]
        
        #Save errors:
        Deltau                  = u_hat - uv_exact
        push!(errs, norm(Deltau)/sqrt(length(u_hat)))
        MDeltau                 = MuProduct(solver.MII, Deltau, solver.nVars)
        errX                    = sqrt( dot(Deltau, MDeltau) / solver.Omega )
        push!(errsX, errX)
        push!(fnorms, norm(fres)/sqrt(length(fres)))
        
        #Update iters:
        ItersToUpdate           -= 1
        
        return flag

    end

    #Define right preconditioned residual gres(A\u_g)=0, u=A\u_g:
    u       = zeros(solver.nVars*solver.fes.nDof)
    function RQNResidual!(u_hat::Vector{Float64},gres::Vector{Float64})
        
        #Compute preconditioned residual gres(A\u_g)=g(u)=f(A\u)=f(u), u=A\u_g
        LSOutput                = LS_solve!(solver.Am_LS.LS, u, u_hat, 
                                            RelTol=RelTol, AbsTol=AbsTol,
                                            Display="notify", MaxIter=solver.LS_iters_max)
        flag, Deltat_CFL        = RhsFun!(solver, 0.0, u , false, gres, solver.Jm)
        if flag<=0
            return -1
        end
        @. gres                 -= fRef
        
        #Returns flag, nIters
        flag                    = LSOutput[1]
        
        #Save errors:
        Deltau                  = u - uv_exact
        push!(errs, norm(Deltau)/sqrt(length(u_hat)))
        MDeltau                 = MuProduct(solver.MII, Deltau, solver.nVars)
        errX                    = sqrt( dot(Deltau, MDeltau) / solver.Omega )
        push!(errsX, errX)
        push!(fnorms, norm(gres)/sqrt(length(gres)))
        
        return flag

    end
    
    #Solve:
    t_ini       = time()
    errs        = zeros(0)
    errsX       = zeros(0)
    gnorms      = zeros(0)
    pnorms      = zeros(0)
    fnorms      = zeros(0)
    if PrecondType == "L"
        LSOutput    = Anderson(FW_NLS((u,gres)->LQNResidual!(u,gres)),
                                solver.uv, UpdateType=AndersonUpdateType,
                                AbsTolX=1e-12, RelTolX=0.0,
                                AbsTolG=0.0, RelTolG=0.0,
                                history=true, memory=AndersonMemory, 
                                MaxIter=solver.LS_iters_max, Display="iter")
        solver.tLS          += time()-t_ini
        solver.uv           .= LSOutput[1]
        LSFlag              = LSOutput[2].flag
        gnorms              = LSOutput[2].gnorms
        pnorms              = LSOutput[2].pnorms
        
    elseif PrecondType == "UpdatedL"
        LSOutput    = Anderson(FW_NLS((u,gres)->UpdatedLQNResidual!(u,gres)),
                                solver.uv, UpdateType=AndersonUpdateType,
                                AbsTolX=1e-12, RelTolX=0.0,
                                AbsTolG=0.0, RelTolG=0.0,
                                history=true, memory=AndersonMemory, 
                                MaxIter=solver.LS_iters_max, Display="iter")
        solver.tLS          += time()-t_ini
        solver.uv           .= LSOutput[1]
        LSFlag              = LSOutput[2].flag
        gnorms              = LSOutput[2].gnorms
        pnorms              = LSOutput[2].pnorms

    elseif PrecondType == "R" 
        #TODO: uhat = Ahat * u, with A the preconditioner, not A*u.
        LSOutput    = Anderson(FW_NLS((u_g,gres)->RQNResidual!(u_g,gres)),
                                LS_precxvector(solver.Am_LS.LS, solver.uv), 
                                UpdateType=AndersonUpdateType,
                                AbsTolX=1e-12, RelTolX=0.0,
                                AbsTolG=0.0, RelTolG=0.0,
                                history=true, memory=AndersonMemory, 
                                MaxIter=solver.LS_iters_max, Display="iter")
        uhat                = LSOutput[1]
        LSFlag              = LSOutput[2].flag
        gnorms              = LSOutput[2].gnorms
        pnorms              = LSOutput[2].pnorms
        LSOutput            = LS_solve!(solver.Am_LS.LS, u, uhat, 
                                        RelTol=RelTol, AbsTol=AbsTol,
                                        Display="notify", MaxIter=solver.LS_iters_max)
        solver.tLS          += time()-t_ini
        solver.uv           .= u
        
    else 
        
        error("PrecondType only accepts R or L")
    end


    solver.tCPU         += time()-t_start

    return LSFlag, fnorms, pnorms, gnorms, errs, errsX

end
