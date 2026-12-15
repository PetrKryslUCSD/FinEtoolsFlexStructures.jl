module ShellCommonModule

using LinearAlgebra: mul!, norm, I
using FinEtools: cross3!, rotmat3!
using FinEtools.FTypesModule:
    FInt, FFlt, FCplxFlt, FFltVec, FIntVec, FFltMat, FIntMat, FMat, FVec, FDataDict

function _loc(ft::Type{T}) where {T<:Real}
    return fill(zero(ft), 1, 3)
end

function _J(ft::Type{T}) where {T<:Real}
    return fill(zero(ft), 3, 2)
end

function _ecoords(__NN, ft::Type{T}) where {T<:Real}
    return fill(zero(ft), __NN, 3)
end

function _edisp(__NN, __NDOF, ft::Type{T}) where {T<:Real}
    return fill(zero(ft), __NN * __NDOF)
end

function _ecoords_e(__NN, ft::Type{T}) where {T<:Real}
    return fill(zero(ft), __NN, 2)
end

function _gradN_e(__NN, ft::Type{T}) where {T<:Real}
    return fill(zero(ft), __NN, 2)
end

function _dofnums(__NN, __NDOF, it::Type{IT}) where {IT<:Integer}
    return fill(zero(it), 1, __NN * __NDOF)
end

function _Bs(__NN, __NDOF, ft::Type{T}) where {T<:Real}
    _Bm = fill(zero(ft), 3, __NN * __NDOF)
    _Bb = fill(zero(ft), 3, __NN * __NDOF)
    _Bs = fill(zero(ft), 2, __NN * __NDOF)
    _DpsBmb = similar(_Bm)
    _DtBs = similar(_Bs)
    return _Bm, _Bb, _Bs, _DpsBmb, _DtBs
end

function _E_G(ft::Type{T}) where {T<:Real}
    return fill(zero(ft), 3, 3)
end

function _A_Es(__NN, ft::Type{T}) where {T<:Real}
    return [fill(zero(ft), 3, 3) for i in 1:__NN]
end

function _nvalid(__NN)
    return fill(false, __NN)
end

function _T(__NN, __NDOF, ft::Type{T}) where {T<:Real}
    return fill(zero(ft), __NN * __NDOF, __NN * __NDOF)
end

function _elmat(__NN, __NDOF, ft::Type{T}) where {T<:Real}
    return fill(zero(ft), __NN * __NDOF, __NN * __NDOF)
end

struct _NodalTriadsE{FT<:Real}
    r::Vector{FT}
    nk_e::Vector{FT}
    nk::Vector{FT}
    f3_e::Vector{FT}
end

function _NodalTriadsE(ft::Type{T}) where {T<:Real}
    _NodalTriadsE(fill(zero(ft), 3), fill(zero(ft), 3), fill(zero(ft), 3), [zero(ft), zero(ft), zero(ft)+1.0])
end

(o::_NodalTriadsE)(A_Es, nvalid, E_G, normals, normal_valid, c) = begin
    # Components of nodal cartesian ordinate systems such that the third
    # direction is the direction of the nodal normal, and the angle to rotate
    # the element normal into the nodal normal is as short as possible; these
    # components are given on the local element coordinate system basis
    # vectors (basis E). If the angle of rotation is excessively small, the
    # nodal matrix is the identity. 
    # 
    # The array `A_Es` holds the triads that are the nodal-to-element
    # transformation matrices. The array `nvalid` indicates for the three nodes
    # which of the normals is valid (`true`).

    for k in eachindex(A_Es)
        o.nk .= vec(view(normals, c[k], :))
        nvalid[k] = normal_valid[c[k]]
        if nvalid[k]
            # If the nodal normal is valid, pull it back into the element frame.
            mul!(o.nk_e, transpose(E_G), o.nk)
        else
            # Otherwise the element normal replaces the nodal normal.
            o.nk_e .= 0.0
            o.nk_e[3] = 1.0
        end
        cross3!(o.r, o.f3_e, o.nk_e)
        if norm(o.r) > 1.0e-12
            o.r .*= atan(norm(o.r), o.nk_e[3]) / norm(o.r)
            rotmat3!(A_Es[k], o.r)
        else
            # A_Es[k] .= I(3)
            A_Es[k] .= 0.0
            A_Es[k][1, 1] = A_Es[k][2, 2] = A_Es[k][3, 3] = 1.0
        end
    end
    return A_Es, nvalid
end

struct _TransfmatGToA{FT<:Real}
    __NN::Int
    __NDOF::Int
    Tblock::Matrix{FT}
end

function _TransfmatGToA(__NN::Int,__NDOF::Int, ft::Type{T}) where {T<:Real}
    _TransfmatGToA(__NN, __NDOF, fill(zero(ft), 3, 3))
end

(o::_TransfmatGToA)(T, A_Es, E_G) = begin
    # Global-to-nodal transformation matrix. 

    # The 3x3 blocks consist of the nodal triad expressed on the global basis.
    # The nodal basis vectors in the array `A_Es[i]` are expressed on the
    # element basis, and are then rotated with `E_G` into the global coordinate
    # system.

    # Output
    # - `T` = transformation matrix, input in the global basis, output in the
    #   nodal basis
    T .= zero(eltype(T))
    for i = 1:o.__NN
        mul!(o.Tblock, transpose(A_Es[i]), transpose(E_G))
        offset = (i - 1) * o.__NDOF
        r = offset+1:offset+3
        @. T[r, r] = o.Tblock
        r = offset+4:offset+6
        @. T[r, r] = o.Tblock
    end
    return T
end


function _transfmat_a_to_e!(__NN, __NDOF, T, A_Es, gradN_e)
    # Nodal-to-element transformation matrix. 
    # - `A_Es` = matrix with the nodal triad vectors in columns, components on
    #   the element basis. Its transpose is the element triad on the nodal
    #   basis vectors.
    # - `gradN_e` = basis function gradients on the element basis.
    # Output
    # - `T` = transformation matrix, input in the nodal basis, output in the
    #   element basis: t_e = T * t_n
    # Rotation degrees of freedom: The drilling rotation of the mid surface
    # produced by the 1/2*(v,x - u,y) effect is linked to the out of plane
    # rotations.
    # Written by Krysl
    # Bugs fixed by David Galbally 2026
    T .= zero(eltype(T))
    for i = 1:__NN
        roffst = (i - 1) * __NDOF
        iA_E = A_Es[i]
        iA_E_33 = iA_E[3, 3]
        for cl = 1:3, rw = 1:3
            T[roffst+rw, roffst+cl] = iA_E[rw, cl]
        end
        for cl = 1:2, rw = 1:2
            T[roffst+3+rw, roffst+3+cl] =
                iA_E[rw, cl] - (1 / iA_E_33) * iA_E[rw, 3] * iA_E[3, cl]   # was iA_E[cl, 3]
        end
        m1 = (1 / iA_E_33) * iA_E[1, 3]
        m2 = (1 / iA_E_33) * iA_E[2, 3]
        for j = 1:__NN
            coffst = (j - 1) * __NDOF
            jA_E = A_Es[j]                                                 # was iA_E
            for k = 1:3
                a3 = 1 / 2 * (jA_E[2, k] * gradN_e[j, 1] - jA_E[1, k] * gradN_e[j, 2])
                T[roffst+4, coffst+k] += m1 * a3
                T[roffst+5, coffst+k] += m2 * a3
            end
        end
    end
    return T
end

function _num_normals(self)
    normals, normal_valid = self._normals, self._normal_valid
    total_normals = length(normal_valid)
    total_invalid_normals = length([v for v in normal_valid if v != true])
    return total_normals, total_invalid_normals
end

end # module