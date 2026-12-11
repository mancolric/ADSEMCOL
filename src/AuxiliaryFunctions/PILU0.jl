#STATIC CONDENSATION + ILU0 PRECONDITIONER.
#
#The degrees of freedom that are to be eliminated by static condensation (slave dofs) 
#must be placed in first order.
#
#The main idea is that we first pivot only in the slave degrees of freedom, and we arrive at 
#   A = L0 Ared
#where L0 is a lower triangular matrix with all the row operations performed until this point,
#and Ared is a not-yet-upper triangular matrix. At this point, due to the block matrix structure,
#the ILU decomposition is exact, that is, A = L0 Ared is not an approximation.
#
#Hence, if the system is Ax=b, we can solve Ared x = L0\b =:bhat. But the slave-master block 
#of Ared is zero, so this is equivalent to solving Ahat_mm x_m = bhat_m. To solve the latter,
#we keep doing the ILU factorization of Ared (so in the end we need the ILU factorization of A).
#However, when solving Ared_mm x_m = bhat_m, we only use the blocks (m,m) in the matrices L,U,
#as well as we need to 

include("basic.jl")

mutable struct PILU0Fact{nb<:Number, int<:Integer} <: Factorization{nb}

    #LU matrices:
    LU          ::SparseMatrixCSC{nb,int}
    N           ::int
    BlockSize   ::int 
    nBlocks     ::int
    
    #pointer to diagonal value of each column:
    diag        ::Vector{int}
    
    #auxiliary vector to perform operations:
    aux         ::Vector{nb}
    
    #permutation vector:
    p           ::Vector{int}
    
    #CSR data:
    u_ptr       ::Vector{int}
    u_cols      ::Vector{int}
    u_ss        ::Vector{int}
    u_diag      ::Vector{int}
    
    #
    PILU0Fact{nb,int}() where {nb<:Number,int<:Integer} = new{nb,int}()
    
end

#---------------------------------------------------------------------------
#STRUCTURE ALLOCATION:

function PILU0_alloc(A::SparseMatrixCSC{nb,int}, BlockSize::int) where {nb<:Number,int<:Integer}

    ILU             = PILU0Fact{nb,int}()
    
    #Size:
    M,N             = size(A)
    if M!=N
        error("Matrix must be square")
    end
    ILU.N           = N
    
    #Block size:
    if mod(N,BlockSize)!=0
        error("A block size $(BlockSize) is not compatible with a matrix size $(N)")
    end
    ILU.BlockSize   = BlockSize
    ILU.nBlocks     = div(N,BlockSize)
    
    #Allocate nnz:
    ILU.LU          = deepcopy(A)
    
    #Pointer to diagonal terms and first master term:
    ILU.diag                            = zeros(int, N)
    @inbounds for jj=1:N
        for ss=A.colptr[jj]:A.colptr[jj+1]-1
            row                         = A.rowval[ss]
            if row==jj
                ILU.diag[jj]            = ss
                break
            end
        end
        
        #Check diagonal element has been found:
        if ILU.diag[jj]         == 0
            error("Diagonal element not found in column $(jj)")
        end
        
    end
    
    #Allocate vector to do operations:
    ILU.aux         = zeros(nb, N)
    
    #Permutation vector:
    ILU.p           = Vector{Int}(1:M)
    
    #Data in CSR format:
    #
    #Count number of nonzeros per row:
    u_aux           = zeros(int, N)
    @inbounds for jj=1:N, ss=A.colptr[jj]:A.colptr[jj+1]-1
        row         = A.rowval[ss]
        u_aux[row]  += 1
    end
    #Save accumulated number of nonzeros per row:
    u_ptr           = ones(int, N+1)
    @inbounds for jj=1:N
        u_ptr[jj+1] = u_ptr[jj]+u_aux[jj]
    end
    #Save columns and ss-pointer for each row:
    u_aux           .= 0    #u_aux[ii] counts how many nnz have appeared in row ii
    u_cols          = zeros(int, u_ptr[N+1]-1)
    u_ss            = zeros(int, u_ptr[N+1]-1)
    u_diag          = zeros(int, N)
    @inbounds for jj=1:N, ss=A.colptr[jj]:A.colptr[jj+1]-1
        row         = A.rowval[ss]
        ptr         = u_ptr[row]+u_aux[row]
        u_cols[ptr] = jj
        u_ss[ptr]   = ss
        u_aux[row]  += 1
        if row==jj
            u_diag[jj]  = ptr
        end
    end
    ILU.u_ptr       = u_ptr
    ILU.u_cols      = u_cols
    ILU.u_ss        = u_ss
    ILU.u_diag      = u_diag 
    
    return ILU
    
end

#---------------------------------------------------------------------------
#PILU FACTORIZATION ALGORITHMS:

function PILU0(A::SparseMatrixCSC{<:Number, <:Integer}, BlockSize::Int)

    ILU           = PILU0_alloc(A, BlockSize)
    PILU0!(ILU, A)
    return ILU
    
end

function PILU0!(ILU::PILU0Fact{nb,int}, A::SparseMatrixCSC{nb,int}) where {nb<:Number, int<:Integer}

    return PILU0_rows!(ILU, A)
    
end

function PILU0_rows!(ILU::PILU0Fact{nb,int}, A::SparseMatrixCSC{nb,int}) where {nb<:Number, int<:Integer}
    
    t_ini           = time()
    
    #Extract variables:
    N               = ILU.N
    LU              = ILU.LU
    colptr          = LU.colptr
    rows            = LU.rowval
    nzval           = LU.nzval
    nzval           .= A.nzval
    diagptr         = ILU.diag
    auxv            = ILU.aux
    @. auxv         = 0.0
    u_ptr           = ILU.u_ptr
    u_cols          = ILU.u_cols
    u_ss            = ILU.u_ss
    u_diag          = ILU.u_diag
    permv           = ILU.p
    permv           .= Vector{Int}(1:N)
    nBlocks         = ILU.nBlocks
    BlockSize       = ILU.BlockSize
    
#     println("Alloc = ", time()-t_ini)
    
    #Loop rows:
    t_pivot         = 0.0
    t_lfacts        = 0.0
    t_columns       = 0.0
    t_erase         = 0.0
    @inbounds for iBlock=1:nBlocks, ilocal=1:BlockSize
    
        #Global row/column:
        ii          = (iBlock-1)*BlockSize + ilocal
        
        #L is currently stored under the diagonal and in columns 1:i-1. The diagonal terms are 1.
        #U is stored in the rest of the matrix.
        #Initially, L=I and U=A.
        
#         t_ini2      = time()
        
        #Current pivot:
        s_ii        = diagptr[ii]
        
        #Get maximum pivot:
        amax        = abs(nzval[s_ii])
        imax        = ii
        for ss=s_ii+1:s_ii+BlockSize-ilocal
            if abs(nzval[ss])>amax
                amax    = abs(nzval[ss])
                imax    = rows[ss]
            end
        end
        
        #Check block is not singular:
        if amax==0.0
            block   = (iBlock-1)*BlockSize+1:iBlock*BlockSize
#             println("A = ")
#             display(A[block, block])
#             println("L U factors = ")
#             display(LU[block, block])
            error("Block $(iBlock) is singular at pivot $(ilocal)")
        end
        
        #Permute row ii with row imax:
        aux         = permv[ii]
        permv[ii]   = permv[imax]
        permv[imax] = aux
        for tt=u_ptr[ii]:u_ptr[ii+1]-1  #Loop row ii
            ss              = u_ss[tt]      #points to row ii
            ss_max          = ss + imax - ii  #points to row imax
            aux             = nzval[ss]
            nzval[ss]       = nzval[ss_max]
            nzval[ss_max]   = aux
        end
        
        #Pivot inverse:
        aii_inv     = 1.0/nzval[s_ii]
        
#         t_pivot     += time()-t_ini2
#         t_ini2      = time()
        
        #Save l_ji factors:
        for ss=s_ii+1:colptr[ii+1]-1
            l_ji        = nzval[ss]*aii_inv
            nzval[ss]   = l_ji
            row         = rows[ss]
            auxv[row]   = l_ji
        end
        
#         t_lfacts    += time()-t_ini2
#         t_ini2      = time()
        
        #Loop columns i+1:N with a_ij!=0:
        for tt=u_diag[ii]+1:u_ptr[ii+1]-1 
        
            jj          = u_cols[tt]
            u_ij        = nzval[u_ss[tt]]
            
            #   F'_i    = F_i
            #   F'_j    = F_j - a_ij/a_ii * F_i
            #which means:
            #   F_i     = F'_i
            #   F_j     = F_j' + a_ij/a_ii * F'_i 
            #That is, L^(i+1) A^(i+1) = A^i 
            
            #Perform row operations in U:
            for ss=u_ss[tt]+1:colptr[jj+1]-1
                row         = rows[ss]                
#                 if nzval[ss]-u_ij*auxv[row]==0.0 && nzval[ss]!=0.0 && row<=8
#                     display("\n")
#                     display(row)
#                     display(u_ij)
#                     display(nzval[ss])
#                     display(auxv[row])
#                     display(nzval[ss]-u_ij*auxv[row])
#                     error("")
#                 end
                nzval[ss]   -= u_ij*auxv[row]
            end
            
        end
        
#         t_columns   += time()-t_ini2
#         t_ini2      = time()
        
        #Erase l_ji factors from auxiliary vector:
        for ss=s_ii+1:colptr[ii+1]-1
            row         = rows[ss]
            auxv[row]   = 0.0
        end
        
#         t_erase     += time()-t_ini2
        
    end
    
#     println("Loop = ", time()-t_ini)
#     println("t_pivot = ", t_pivot)
#     println("t_lfacts = ", t_lfacts)
#     println("t_columns = ", t_columns)
#     println("t_erase = ", t_erase)
#     println("t_reduced = ", t_reduced)
    
    #Check pivots:
#     a_diag      = nzval[diagptr]
#     aux         = findfirst(a_diag.==zero(nb))
#     if !isnothing(aux)
#         error("Pivot $(aux) is zero")
#     end
    
    return
    
end

#---------------------------------------------------------------------------
#GET L,U MATRICES (NOT OPTIMIZED):

#Get sparse matrices for L and U factors:
function LUFactors(F::PILU0Fact{<:Number,<:Integer}; pivot::Int=F.N)

    return LUFactors_rows(F, pivot=pivot)
    
end

function LUFactors_rows(F::PILU0Fact{<:Number,<:Integer}; pivot::Int=F.N) 

    iv, jv, sv  = findnz(F.LU)
    aux         = @. $findall(iv<=jv || jv>pivot)
    U           = sparse(iv[aux], jv[aux], sv[aux], F.N, F.N)
    aux         = @. $findall(iv==jv)
    sv[aux]     .= 1.0
    aux         = @. $findall(iv==jv || (iv>=jv && jv<=pivot))
    L           = sparse(iv[aux], jv[aux], sv[aux], F.N, F.N)
    
    return L,U
    
end

#---------------------------------------------------------------------------
#SOLUTION OF LU SYSTEMS:

#Standard ILU solution U\(L\b)):
import LinearAlgebra: ldiv!

function ldiv!(x::AbstractVector{nb}, F::PILU0Fact{nb, int}, 
    b::AbstractVector{nb}) where {nb<:Number, int<:Integer}
    
    return ldiv_rows!(x, F, b)
    
end

function ldiv_rows!(x::AbstractVector{nb}, F::PILU0Fact{nb, int}, 
    b::AbstractVector{nb}) where {nb<:Number, int<:Integer}
    
    colptr  = F.LU.colptr
    rows    = F.LU.rowval
    nzval   = F.LU.nzval
    diag    = F.diag
    N       = F.N
    auxv    = F.aux
    
#     t_ini   = time()
    
    #Solve Ux = L\(Pb). Both r.h.s. and Ux are stored in aux:
    auxv           .= b[F.p]
    @inbounds for jj=1:N
    
        #Solve L_jj*(Ux)_j = aux_j. Since L_jj=1. (Ux)_j=aux_j
        Ux_jj           = auxv[jj]
        
        #Modify r.h.s. and save in aux:
        for ss=diag[jj]+1:colptr[jj+1]-1
            row         = rows[ss]
            auxv[row]   -= nzval[ss]*Ux_jj
        end
        
    end
    
#     println("L^{-1} b: ", time()-t_ini)
    
    #Solve x=U\(Ux). R.h.s. is stored in aux and x is stored in x.
    @inbounds for jj=N:-1:1
    
        #Solve x_j = aux_j:
        s_jj            = diag[jj]
        x_jj            = auxv[jj]/nzval[s_jj]
        x[jj]           = x_jj
        
        #Modify r.h.s.:
        for ss=colptr[jj]:s_jj-1
            row         = rows[ss]
            auxv[row]   -= nzval[ss]*x_jj
        end
        
    end
    
#     println("U^{-1} y: ", time()-t_ini)
    
    #DEBUG:
#     z       = F.Ared_mm * x
#     println("z: ", time()-t_ini)
    
    return
    
end
