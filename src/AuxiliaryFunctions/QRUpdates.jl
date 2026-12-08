include("basic.jl")

#Stable QR factorizations. Based on
#   Daniel, J.W., Gragg, W.B., Kaufman, L., Stewart, G.W., 1976. 
#   Reorthogonalization and stable algorithms for updating the Gram-Schmidt QR factorization. 
#   Math. Comp. 30, 772–795. https://doi.org/10.1090/S0025-5718-1976-0431641-8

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
    
    return
    
end

#Update QR factorization in-place. Note: The last columns of Q and R are to be 
#disregarded and modified in-place by their new values. I.e., Q and R must provide
#space for the new values.
function QR_AddColumn!(Q::AbstractMatrix{T}, R::AbstractMatrix{T}, v::AbstractVector{T}, 
    pos::Int; RelTol::Float64=1e-6, AbsTol::Float64=1e-8, MaxIter::Int=5) where T<:Number
    
    #Sizes:
    m,n          = size(Q)
    if size(R,1)!=size(R,2) || size(R,1)!=n
        error("Dimensions of Q are $(m)x$(n) and dimensions of R are $(size(R,1))x$(size(R,2))")
    end
 
    #Compute GS factorization of v:
    q           = view(Q,:,n)
    r           = zeros(n-1)
    rho         = zeros(1)
    GramSchmidt!(view(Q,:,1:n-1), v, q, r, rho, RelTol=RelTol, AbsTol=AbsTol, MaxIter=MaxIter)
    
    #Construct matrices Qtilde and Rtilde in 
    #[A1, v, A2] = ... = [Q q] * [  R1  r   R2
    #                               0^T rho 0^T ]
    #Qtilde is already constructed in Q
    @inbounds for jj=n-1:-1:pos
        BLAS.copy!(view(R,:,jj+1), view(R,:,jj))
    end
    BLAS.copy!(view(R,1:n-1,pos), r)
    R[n,pos]    = rho[1]
        
    #Perform Givens operations on rows of R and columns of Q:
    aux1v       = zeros(m)
    @inbounds for ii=n-1:-1:pos   #create zeros below ii in column pos:
        
        #Compute coefficients:
        eta     = sqrt(R[ii,pos]*R[ii,pos] + R[ii+1,pos]*R[ii+1,pos])
        c       = R[ii,pos]/eta
        s       = R[ii+1,pos]/eta

        #Apply operations on rows ii, ii+1, column pos of R:
        R[ii,pos]   = c*R[ii,pos] + s*R[ii+1,pos]
        R[ii+1,pos] = 0
        
        #Apply operations on rows ii, ii+1, columns ii+1:n
        for jj=ii+1:n
            y1          = c*R[ii,jj]+s*R[ii+1,jj]
            y2          = s*R[ii,jj]-c*R[ii+1,jj]
            R[ii,jj]    = y1
            R[ii+1,jj]  = y2
        end
        
        #Apply operations on columns of Q:
        BLAS.axpby!(c, view(Q,:,ii), 0.0, aux1v)
        BLAS.axpby!(s, view(Q,:,ii+1), 1.0, aux1v) #aux1v is new column ii
        BLAS.axpby!(s, view(Q,:,ii), -c, view(Q,:,ii+1))
        BLAS.copy!(view(Q,:,ii), aux1v)

    end
    
    return
    
end

#Delete column in position pos. Last column in Q is set to zero, same happens with 
#last row and last column of R.
function QR_DeleteColumn!(Q::AbstractMatrix{T}, R::AbstractMatrix{T}, pos::Int) where T<:Number

    #Sizes:
    m,n          = size(Q)
    if size(R,1)!=size(R,2) || size(R,1)!=n
        error("Dimensions of Q are $(m)x$(n) and dimensions of R are $(size(R,1))x$(size(R,2))")
    end
    
    #Construct matrices Qtilde and Rtilde in
    #[A1, A2] = Q [R1 R2]
    #Qtilde = Q
    for jj=pos:n-1
        BLAS.copy!(view(R,:,jj), view(R,:,jj+1))
    end
    BLAS.scal!(0.0, view(R,:,n))
    
    #Apply operations on rows of R and cols of Q:
    aux1v       = zeros(m)
    @inbounds for ii=pos:n-1  #create zeros below (ii,ii), i.e., in (ii+1,ii)
        
        #Compute coefficients:
        eta     = sqrt(R[ii,ii]*R[ii,ii] + R[ii+1,ii]*R[ii+1,ii])
        c       = R[ii,ii]/eta
        s       = R[ii+1,ii]/eta
        
        #Apply operations on rows ii, ii+1, column ii of R:
        R[ii,ii]    = c*R[ii,ii] + s*R[ii+1,ii]
        R[ii+1,ii]  = 0

        #Idem with rows ii, ii+1, columns ii+1:n-1 of R:
        for jj=ii+1:n-1
            y1          = c*R[ii,jj]+s*R[ii+1,jj]
            y2          = s*R[ii,jj]-c*R[ii+1,jj]
            R[ii,jj]    = y1
            R[ii+1,jj]  = y2
        end
        
        #Same with columns ii and ii+1 of Q:
        BLAS.axpby!(c, view(Q,:,ii), 0.0, aux1v)
        BLAS.axpby!(s, view(Q,:,ii+1), 1.0, aux1v)  #aux1v -> new col ii of Q
        BLAS.axpby!(s, view(Q,:,ii), -c, view(Q,:,ii+1))    #new col ii+1 of Q
        BLAS.copy!(view(Q,:,ii), aux1v)
        
    end
    
    #The value of Q[:,n] does not have any influence
    #since last row of R is zero, and therefore Q[:,n] is always multiplied by zero. 
    #Nevertheless, we set Q[:,n] to zero for clarity:
    BLAS.scal!(0.0, view(Q,:,n))
    
    return
    
end

#Compute x=(QR)\b:
function QR_ldiv!(x::AbstractVector{T}, Q::AbstractMatrix{T}, R::AbstractMatrix{T},
    b::AbstractVector{T}) where T<:Number
    
    #Check dimensions:
    m,n         = size(Q)
    if length(b)!=m
        error("Q is of size $(m)x$(n) and b is of length $(length(b))")
    elseif length(x)!=n
        error("Q is of size $(m)x$(n) and x is of length $(length(x))")
    elseif size(R,1)!=n || size(R,2)!=n
        error("Q is of size $(m)x$(n) and R is of size $(size(R,1))x$(size(R,2))")
    end
    
    #Overwrite x with Q^T b:
    BLAS.gemv!('T', 1.0, Q, b, 0.0, x)
    
    #Solve Rx = Q^T b recursively:
    @inbounds for jj=n:-1:1
        #Compute x_ii:
        x[jj]       /= R[jj,jj]
        #Modify rhs:
        for ii=1:jj-1
            x[ii]   -= R[ii,jj]*x[jj]
        end
    end
    
end
