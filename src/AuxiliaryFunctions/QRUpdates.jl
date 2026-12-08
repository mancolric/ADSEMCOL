include("basic.jl")

function GramSchmidt(Q::AbstractMatrix{T}, v::AbstractVector{T};
    RelTol::Float64=1e-6, AbsTol::Float64=1e-8, MaxIter::Int=5) where T<:Number
    
    m,n     = size(Q)
    q       = zeros(m)
    r       = zeros(n)
    rho     = zeros(1)
    GramSchmidt!(Q,v,q,r,rho, RelTol=RelTol, AbsTol=AbsTol, MaxIter=MaxIter)
    return q, r, rho 
end
    
function GramSchmidt!(Q::AbstractMatrix{T}, v::AbstractVector{T}, 
    q::AbstractVector{T}, r::AbstractVector{T}, rho::AbstractVector{T};  
    RelTol::Float64=1e-6, AbsTol::Float64=1e-8, MaxIter::Int=5) where T<:Number

    m,n     = size(Q)
    if length(v)!=m
        error("Q has size $(m)x$(n) and v has length $(length(v))")
    end
    if length(r)!=n
        error("Q has size $(m)x$(n) and r has length $(length(r))")
    end
    BLAS.axpby!(1.0, v, 0.0, q) #Residual vector to be projected
    BLAS.scal!(0.0, r)          #Coefficients of the QR decomposition 
    pi_q    = @. 0.0*v          #Projection of q onto Col(Q)
    alpha_k = @. 0.0*r          #Coefficients of the projection pi_q
    nIter   = 0
    while true
        
        #Project q onto Col(Q): 
        BLAS.gemv!('T', 1.0, Q, q, 0.0, alpha_k)        #alpha_k = Q^T q
        BLAS.gemv!('N', 1.0, Q, alpha_k, 0.0, pi_q)     #pi_q = Q*alpha_k
        
        #Update Coefficients r:
        BLAS.axpby!(1.0, alpha_k, 1.0, r)
        
        #Compute residual vector:
        BLAS.axpby!(-1.0, pi_q, 1.0, q)     #q <- q - pi q 
        
        #Exit loop:
        nIter   += 1
        if norm(pi_q)<=RelTol*norm(q)+AbsTol
            break
        elseif nIter>=MaxIter
            printstyled("Unable to ortogonalize, |pi q|=$(norm(pi_q)), |q|=$(norm(q)) \n", color=:light_yellow)
            break
        end
        
    end
    
    #Compute rho and normalize q:
    rho[1]      = norm(q)
    BLAS.scal!(1.0/rho[1], q)
    
end

#Update QR factorization in-place. Note: The last columns of Q and R are to be 
#disregarded.
function QR_AddColumn!(Q::AbstractMatrix{T}, R::AbstractMatrix{T}, v::AbstractVector{T}, 
    pos::Int; RelTol::Float64=1e-6, AbsTol::Float64=1e-8, MaxIter::Int=5) where T<:Number
    
    #Sizes:
    m,n          = size(q)
    if size(R,1)!=size(R,2) || size(R,1)!=n
        error("Dimensions of Q are $(m)x$(n) and dimensions of R are $(size(R,1))x$(size(R,2))")
    end
 
    #Compute GS factorization of v:
    q           = view(Q,:,n)
    r           = zeros(n-1)
    rho         = zeros(1)
    GramSchmidt!(view(Q,:,n-1), v, q, r, rho, RelTol=RelTol, AbsTol=AbsTol, MaxIter=MaxIter)
    
    #Construct matrices Qtilde and Rtilde in 
    #[A1, v, A2] = ... = [Q q] * [  R1  r   R2
    #                               0^T rho 0^T ]
    #Qtilde is already constructed in Q
    for jj=n-1:-1:pos
        BLAS.copy!(view(R,:,jj+1), view(R,:,jj))
    end
    BLAS.copy!(view(R,1:n-1,pos), r)
    R[n,pos]    = rho[1]
    
    #Perform Givens operations on rows of R and columns of Q:
    aux1v       = zeros(m)
    @warn "inbounds"
    for ii=n-1:-1:pos   #create zeros below ii in column pos:
        
        #Compute coefficients:
        eta     = sqrt(R[ii,pos]*R[ii,pos] + R[ii+1,pos]*R[ii+1,pos])
        c       = R[ii,pos]/eta
        s       = R[ii+1,pos]/eta

        #Apply operations on rows ii, ii+1, column pos of R:
        display(s*R[ii,pos]-c*R[ii+1,pos])
        error("")
        R[ii,pos]   = c*R[ii,pos] + s*R[ii+1,pos]
        #R[ii+1,pos] = 0
        
        #Apply operations on rows ii, ii+1, columns ii+1:n
        for jj=ii+1:n
            y1          = c*R[ii,jj]+s*R[ii+1,jj]
            y2          = s*R[ii,jj]-c*R[ii+1,jj]
            R[ii,jj]    = y1
            R[ii+1,jj]  = y2
        end
        
        #Apply operations of columns:
        BLAS.axpby!(c, view(Q,:,ii), 0.0, aux1v)
        BLAS.axpby!(s, view(Q,:,ii+1), 1.0, aux1v) #aux1v is new column ii
        BLAS.axpby!(s, view(Q,:,ii), -c, view(Q,:,ii+1))
        BLAS.copy!(view(Q,:,ii), aux1v)
        
    end
    
end
