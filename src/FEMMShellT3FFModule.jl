"""
Module for operations on interiors of domains to construct system matrices and
system vectors for linear homogenous shells using the robust flat-facet
three-node triangular finite element (T3FF).
"""
module FEMMShellT3FFModule

using LinearAlgebra: norm, Transpose, mul!, diag, eigen, I, dot, rank
using Statistics: mean
using FinEtools
using FinEtools.FTypesModule:
    FInt, FFlt, FCplxFlt, FFltVec, FIntVec, FFltMat, FIntMat, FMat, FVec, FDataDict
import FinEtools.FESetModule: gradN!, nodesperelem, manifdim
using FinEtools.IntegDomainModule: IntegDomain, integrationdata, Jacobianvolume
import FinEtools.FEMMBaseModule: associategeometry!
import FinEtools.FEMMBaseModule: inspectintegpoints
using FinEtoolsDeforLinear.MatDeforLinearElasticModule:
    tangentmoduli!, update!, thermalstrain!
using FinEtools.MatrixUtilityModule:
    add_btdb_ut_only!, complete_lt!, locjac!, add_nnt_ut_only!, add_btsigma!
using ..FESetShellT3Module: FESetShellT3
using ..TransformerModule: TransformerQtEQ, Layup2ElementAngle
using ..ShellCommonModule: _loc, _J, _ecoords, 
    _edisp, _ecoords_e, _gradN_e, _dofnums, _Bs, _E_G, 
    _A_Es, _nvalid, _T, _elmat, _TransfmatGToA, _NodalTriadsE, _transfmat_a_to_e!
    

const __NN = 3 # number of nodes
const __NDOF = 6 # number of degrees of freedom per node

# Formulation for the transverse shear stiffness which averages the
# strain-displacement matrix.
const __TRANSV_SHEAR_FORMULATION_AVERAGE_B = 0
# Formulation for the transverse shear stiffness which averages the
# stiffness matrix.
const __TRANSV_SHEAR_FORMULATION_AVERAGE_K = 1


# Lyly et al 1993 stabilization function for the shear term.
_stab_fun(t, h) = t^2 / (t^2 + (5 / 12 / 1.5) * h^2)

"""
    mutable struct FEMMShellT3FF{ID<:IntegDomain{S} where {S<:FESetT3}, T<:Real, F<:Function, CS<:CSys{T}, M} <: AbstractFEMM

Type for the finite element modeling machine of the T3 triangular Flat-Facet
shell with the Discrete Shear Gap technology and a consistent handling of the
normals. 

With averaging of the transverse strain-displacement matrix or averaging of the
transverse shear stiffness matrix to provide isotropic transverse shear
response. 

Also, the formulation is developed to correctly handle the coupling of twisting
moments and transverse shear (such as in the twisted beam or the Raasch hook
problems) by incorporating "nodal" normals.

Some of the programming developed consistently with the paper

[1] Cui et al, Analysis of plates and shells using an edge-based smoothed finite
element method, Comput Mech (2010) 45:141–156 DOI 10.1007/s00466-009-0429-9

The stabilization factor of the shear term of

[2] Mikko Lyly, Rolf Stenberg and Teemu Vihinen, A stable bilinear element for
the Reissner-Mindlin plate model Computer Methods in Applied Mechanics and
Engineering 110 (1993) 343-357 

is incorporated. Refer to expressions (3.12) and (3.13).

The treatment of the transformation between the element and nodal coordinates
is carried out using a clean alternative to the publication

[3] Finite Elements in Analysis and Design 30 (1998) 235—242
The treatment of shell normals in finite element analysis
Richard H. MacNeal, Charles T. Wilson, Robert L. Harder, Claus C. Hoﬀ
The MacNeal-Schwendler Corporation, 815 Colorado Blvd., Los Angeles, CA 90041, USA

The formula for the element to nodal basis transformation is derived from the
expression

    [theta]_n = [A]_E^T [theta]_e + [A_3,1:3]_E^T [alpha_3]_e

by disconnecting the drilling degree of freedom from the bending degrees of
freedom in the nodal basis.

The following features are incorporated to deal with nodal normals:
- Nodal normals are averages of the normals of elements that meet at a node.
- A crease in the surface is taken into account. In that case the normal are not
  averaged across the crease. At the nodes along the crease every element uses
  the normal to its surface instead of the nodal normal.

Configuration:

These attributes of the FEMM can be set after it's been created.
- `transv_shear_formulation`: which formulation for the transverse shear stiffness? 
    + `FEMMShellT3FFModule.__TRANSV_SHEAR_FORMULATION_AVERAGE_B` - averaged strains (default)
    + `FEMMShellT3FFModule.__TRANSV_SHEAR_FORMULATION_AVERAGE_K` - averaged stiffness
- `drilling_stiffness_scale`: multiplier of the generalized stiffness coefficient
- `threshold_angle`: angle in degrees. If a nodal normal subtends angle bigger
    then this threshold, the nodal normal at that note is marked as invalid.
- `stab_fun`: function of `(t, h)` (`t` = thickness, `h` = element size) 
    to compute the multiplier of the element size, used to stabilize 
    transverse shear stiffness.
"""
mutable struct FEMMShellT3FF{ID<:IntegDomain{S} where {S<:FESetT3}, T<:Real, F<:Function, CS<:CSys{T}, M} <: AbstractFEMM
    integdomain::ID # integration domain data
    mcsys::CS # updater of the material orientation matrix
    material::M # material object.
    transv_shear_formulation::FInt
    drilling_stiffness_scale::T
    threshold_angle::T
    stab_fun::F # default is Lyly et al 1993 stabilization factor for the shear term
    _associatedgeometry::Bool
    _normals::Matrix{T}
    _normal_valid::Vector{Bool}
end

_number_type(femm::FEMMShellT3FF{ID, T, CS}) where {ID, T, CS} = T


"""
    FEMMShellT3FF(
        integdomain::ID,
        mcsys::CSys,
        material::M,
    ) where {IntegDomain{S} where {S<:FESetT3}, CS<:CSys, M}

Constructor of the T3FF shell FEMM.
"""
function FEMMShellT3FF(
    integdomain::ID,
    mcsys::CS,
    material::M,
    stab_fun::F = _stab_fun,
) where {ID<:IntegDomain{S} where {S<:FESetT3}, T<:Real, CS<:CSys{T}, F<:Function, M}
    _nnmax = 0
    for j in eachindex(integdomain.fes)
        for k in eachindex(integdomain.fes.conn[j])
            _nnmax = max(_nnmax, integdomain.fes.conn[j][k])
        end
    end
    _normals = fill(zero(T), _nnmax, 3)
    _normal_valid = fill(true, _nnmax)
    
    @assert delegateof(integdomain.fes) === FESetShellT3()

    return FEMMShellT3FF(
        integdomain,
        mcsys,
        material,
        # transv_shear_formulation::FInt
        # drilling_stiffness_scale::Float64
        # threshold_angle::Float64
        __TRANSV_SHEAR_FORMULATION_AVERAGE_B,
        T(1.0),
        T(30.0),
        stab_fun,
        false,
        _normals,
        _normal_valid,
    )
end

function isoparametric!(E_G, XYZ, J0, feid, qpid)
    return _e_g!(E_G, J0)
end

function _compute_nodal_normal!(n, mcsys::CSys, XYZ, J0, feid, qpid)
    updatecsmat!(mcsys, reshape(XYZ, 1, 3), J0, feid, qpid)
    n[:] .= csmat(mcsys)[:, 3]
    return n
end

"""
    FEMMShellT3FF(
        integdomain::ID,
        material::M,
        stab_fun::F = _stab_fun,
    ) where {ID<:IntegDomain{S} where {S<:FESetT3}, F<:Function, M}

Constructor of the T3FF shell FEMM.
"""
function FEMMShellT3FF(
    integdomain::ID,
    material::M,
    stab_fun::F = _stab_fun,
) where {ID<:IntegDomain{S} where {S<:FESetT3}, F<:Function, M}
    return FEMMShellT3FF(integdomain, CSys(3, 3, zero(Float64), isoparametric!), material, stab_fun)
end

"""
    make(integdomain, material, stab_fun::F = _stab_fun) where {F<:Function}

Make a T3FF FEMM from the integration domain,  and a material.
Default isoparametric method for computing the normals is used.
"""
function make(integdomain, material, stab_fun::F = _stab_fun) where {F<:Function}
    return FEMMShellT3FF(integdomain, material, stab_fun)
end

"""
    make(integdomain, mcsys, material, stab_fun::F = _stab_fun) where {F<:Function}

Make a T3FF FEMM from the integration domain, a coordinate system to define the
orientation of the normals, and a material.
"""
function make(integdomain, mcsys, material, stab_fun::F = _stab_fun) where {F<:Function}
    return FEMMShellT3FF(integdomain, mcsys, material, stab_fun)
end

function _compute_J!(J0, ecoords)
    # Compute the Jacobian matrix: the Jacobian matrix is constant within the
    # triangle
    # x, y, z = ecoords[2, :].-ecoords[1, :]
    # J0[:, 1] .= (x, y, z)
    # x, y, z = ecoords[3, :].-ecoords[1, :]
    # J0[:, 2] .= (x, y, z)
    for j = 1:3
        J0[j, 1] = ecoords[2, j] - ecoords[1, j]
        J0[j, 2] = ecoords[3, j] - ecoords[1, j]
    end
    return J0
end

function _e_g!(E_G, J0)
    # J0[:, 1] is the tangent to the coordinate curve 1
    for j = 1:3
        E_G[j, 1] = J0[j, 1]
    end
    n = sqrt(E_G[1, 1]^2 + E_G[2, 1]^2 + E_G[3, 1]^2)
    for j = 1:3
        E_G[j, 1] /= n
    end
    # J0[:, 2] is the tangent to the coordinate curve 2
    # Now compute the normal
    E_G[1, 3] = -E_G[3, 1] * J0[2, 2] + E_G[2, 1] * J0[3, 2]
    E_G[2, 3] = E_G[3, 1] * J0[1, 2] - E_G[1, 1] * J0[3, 2]
    E_G[3, 3] = -E_G[2, 1] * J0[1, 2] + E_G[1, 1] * J0[2, 2]
    n = sqrt(E_G[1, 3]^2 + E_G[2, 3]^2 + E_G[3, 3]^2)
    for j = 1:3
        E_G[j, 3] /= n
    end
    E_G[1, 2] = -E_G[3, 3] * E_G[2, 1] + E_G[2, 3] * E_G[3, 1]
    E_G[2, 2] = E_G[3, 3] * E_G[1, 1] - E_G[1, 3] * E_G[3, 1]
    E_G[3, 2] = -E_G[2, 3] * E_G[1, 1] + E_G[1, 3] * E_G[2, 1]
    return E_G
end

function _ecoords_e!(ecoords_e, J0, E_G)
    ecoords_e[1, 1] = ecoords_e[1, 2] = 0.0
    ecoords_e[2, 1] = dot(view(J0, :, 1), view(E_G, :, 1))
    ecoords_e[2, 2] = dot(view(J0, :, 1), view(E_G, :, 2))
    ecoords_e[3, 1] = dot(view(J0, :, 2), view(E_G, :, 1))
    ecoords_e[3, 2] = dot(view(J0, :, 2), view(E_G, :, 2))
    return ecoords_e
end

function _centroid!(centroid, ecoords)
    centroid[1] = (ecoords[1, 1] + ecoords[2, 1] + ecoords[3, 1]) / 3
    centroid[2] = (ecoords[1, 2] + ecoords[2, 2] + ecoords[3, 2]) / 3
    centroid[3] = (ecoords[1, 3] + ecoords[2, 3] + ecoords[3, 3]) / 3
    return centroid
end



function _gradN_e_Ae!(gradN_e, ecoords_e)
    # Compute the gradient with respect to the element coordinates, three
    # gradients in two coordinates, and the area of the triangle
    # a, b = ecoords_e[2, :] .- ecoords_e[1, :]
    # c, d = ecoords_e[3, :] .- ecoords_e[1, :]
    # J = (a*d - b*c)
    # gradN_e[:] .= ((b-d)/J, d/J, -b/J, (c-a)/J, -c/J, a/J)
    a = ecoords_e[2, 1] - ecoords_e[1, 1]
    b = ecoords_e[2, 2] - ecoords_e[1, 2]
    c = ecoords_e[3, 1] - ecoords_e[1, 1]
    d = ecoords_e[3, 2] - ecoords_e[1, 2]
    J = (a * d - b * c)
    gradN_e[1, 1] = (b - d) / J
    gradN_e[2, 1] = d / J
    gradN_e[3, 1] = -b / J
    gradN_e[1, 2] = (c - a) / J
    gradN_e[2, 2] = -c / J
    gradN_e[3, 2] = a / J
    return gradN_e, J / 2
end

function _add_Bsmat_o!(Bs, ecoords_e, Ae, ordering)
    # Compute the linear transverse shear strain-displacement matrix for one
    # particular ordering of the nodes. The computed entries are ADDED. The
    # matrix is NOT zeroed out initially. That is the responsibility of the
    # caller.

    # Orientation 
    s, p, q = ordering
    a = ecoords_e[p, 1] - ecoords_e[s, 1]
    b = ecoords_e[p, 2] - ecoords_e[s, 2]
    c = ecoords_e[q, 1] - ecoords_e[s, 1]
    d = ecoords_e[q, 2] - ecoords_e[s, 2]
    m = (1 / 2 / Ae) # multiplier

    # The first node in the triangle 
    # Node s
    co = (s - 1) * 6 # column offset
    Bs[1, co+3] += m * (b - d)
    Bs[1, co+5] += m * (Ae)
    Bs[2, co+3] += m * (c - a)
    Bs[2, co+4] += m * (-Ae)
    # The other two nodes
    # Node p
    co = (p - 1) * 6 # column offset
    Bs[1, co+3] += m * (d)
    Bs[1, co+4] += m * (-b * d / 2)
    Bs[1, co+5] += m * (a * d / 2)
    Bs[2, co+3] += m * (-c)
    Bs[2, co+4] += m * (b * c / 2)
    Bs[2, co+5] += m * (-a * c / 2)
    # Node q
    co = (q - 1) * 6 # column offset
    Bs[1, co+3] += m * (-b)
    Bs[1, co+4] += m * (b * d / 2)
    Bs[1, co+5] += m * (-b * c / 2)
    Bs[2, co+3] += m * (a)
    Bs[2, co+4] += m * (-a * d / 2)
    Bs[2, co+5] += m * (a * c / 2)

    return Bs
end

function _Bsmat!(Bs, ecoords_e, Ae)
    # Compute the linear transverse shear strain-displacement matrix.
    Bs .= zero(eltype(Bs)) # Zero out initially, then add the three contributions  
    _add_Bsmat_o!(Bs, ecoords_e, Ae, (1, 2, 3))
    _add_Bsmat_o!(Bs, ecoords_e, Ae, (2, 3, 1))
    _add_Bsmat_o!(Bs, ecoords_e, Ae, (3, 1, 2))
    # Now averaging of the three contributions
    Bs .*= (1 / 3)
    return Bs
end

function _Bmmat!(Bm, gradN)
    # Compute the linear membrane strain-displacement matrix.
    fill!(Bm, zero(eltype(Bm)))
    for i = 1:__NN
        Bm[1, 6*(i-1)+1] = gradN[i, 1]
        Bm[2, 6*(i-1)+2] = gradN[i, 2]
        Bm[3, 6*(i-1)+1] = gradN[i, 2]
        Bm[3, 6*(i-1)+2] = gradN[i, 1]
    end
end

function _Bbmat!(Bb, gradN)
    # Compute the linear, displacement independent, curvature-displacement/rotation
    # matrix for a shell quadrilateral element with nfens=3 nodes. Displacements and
    # rotations are in a local coordinate system.
    fill!(Bb, zero(eltype(Bb)))
    for i = 1:__NN
        Bb[1, 6*(i-1)+5] = gradN[i, 1]
        Bb[2, 6*(i-1)+4] = -gradN[i, 2]
        Bb[3, 6*(i-1)+4] = -gradN[i, 1]
        Bb[3, 6*(i-1)+5] = gradN[i, 2]
    end
end

"""
    associategeometry!(self::FEMMShellT3FF,  geom::NodalField{FFlt})

Associate geometry with the FEMM. 

In this case it means evaluate the nodal normals.
"""
function associategeometry!(self::FEMMShellT3FF, geom::NodalField{FFlt})
    threshold_angle = self.threshold_angle
    FT = _number_type(self)
    J0 = _J(FT)
    E_G = _E_G(FT)
    normals, normal_valid = self._normals, self._normal_valid
    nnormal = fill(zero(FT), 3)

    # Compute the normals at the nodes
    for el in eachindex(self.integdomain.fes)
        i, j, k = self.integdomain.fes.conn[el]
        J0[:, 1] = geom.values[j, :] - geom.values[i, :]
        J0[:, 2] = geom.values[k, :] - geom.values[i, :]
        for n in [i, j, k]
            _compute_nodal_normal!(nnormal, self.mcsys, geom.values[n, :], J0, el, 0)
            normals[n, :] .+= nnormal
        end
    end

    # Normalize to unit length
    for j in axes(normals, 1)
        nn = norm(normals[j, :])
        if nn > 0.0
            normals[j, :] ./= nn
        end
    end

    # Now perform a second pass. If the nodal normal differs by a substantial
    # amount from the element normals, zero out the nodal normal to indicate
    # that the nodal normal should not be used at that vertex. 
    ntolerance = 1 - sqrt(1 - sin(threshold_angle / 180 * pi)^2)
    for el in eachindex(self.integdomain.fes)
        i, j, k = self.integdomain.fes.conn[el]
        _compute_J!(J0, geom.values[[i, j, k], :])
        for n in [i, j, k]
            _e_g!(E_G, J0)
            nd = dot(normals[n, :], E_G[:, 3])
            if nd < 1 - ntolerance
                normal_valid[n] = false
            end
        end
    end

    # Mark the engine as being associated with geometry
    self._associatedgeometry = true
    return self
end

function _shell_material_stiffness(material)
    # Compute the two material stiffness matrices: the plane stress matrix, and
    # the transverse shear matrix
    D = fill(0.0, 6, 6)
    t::FFlt, dt::FFlt, loc::FFltMat, label::FInt = 0.0, 0.0, [0.0 0.0 0.0], 0
    tangentmoduli!(material, D, t, dt, loc, label)
    Dps = fill(0.0, 3, 3)
    Dps[1:2, 1:2] =
        D[1:2, 1:2] - (reshape(D[1:2, 3], 2, 1) * reshape(D[3, 1:2], 1, 2)) / D[3, 3]
    ix = [1, 2, 4]
    for i = 1:3
        Dps[3, i] = Dps[i, 3] = D[4, ix[i]]
    end
    Dt = fill(0.0, 2, 2)
    ix = [5, 6]
    for i = 1:2
        Dt[i, i] = D[ix[i], ix[i]]
    end
    return Dps, Dt
end

"""
    stiffness(self::FEMMShellT3FF, assembler::ASS, geom0::NodalField{FFlt}, u1::NodalField{TI}, Rfield1::NodalField{TI}, dchi::NodalField{TI}) where {ASS<:AbstractSysmatAssembler, TI<:Number}

Compute the material stiffness matrix.
"""
function stiffness(
    self::FEMMShellT3FF,
    assembler::ASS,
    geom0::NodalField{FFlt},
    u1::NodalField{TI},
    Rfield1::NodalField{TI},
    dchi::NodalField{TI},
) where {ASS<:AbstractSysmatAssembler,TI<:Number}
    @assert self._associatedgeometry == true
    fes = self.integdomain.fes
    label = self.integdomain.fes.label
    normals, normal_valid = self._normals, self._normal_valid
    FT = _number_type(self)
    centroid, J0 = _loc(FT), _J(FT)
    ecoords, ecoords_e, gradN_e = _ecoords(__NN, FT), _ecoords_e(__NN, FT), _gradN_e(__NN, FT)
    dofnums = _dofnums(__NN, __NDOF, eltype(dchi.dofnums)) 
    E_G, A_Es, nvalid = _E_G(FT), _A_Es(__NN, FT), _nvalid(__NN)
    T = _T(__NN, __NDOF, FT)
    elmat = _elmat(__NN, __NDOF, FT)
    transformwith = TransformerQtEQ(elmat)
    _nodal_triads_e! = _NodalTriadsE(FT)
    _transfmat_g_to_a! = _TransfmatGToA(__NN, __NDOF, FT)
    Bm, Bb, Bs, DpsBmb, DtBs = _Bs(__NN, __NDOF, FT)
    Dps, Dt = _shell_material_stiffness(self.material)
    scf = 5 / 6  # shear correction factor
    Dt .*= scf
    ipc = [(1.0 / 3) (1.0 / 3)]
    drilling_stiffness_scale = self.drilling_stiffness_scale
    transv_shear_formulation = self.transv_shear_formulation
    stab_fun = self.stab_fun
    startassembly!(
        assembler,
        size(elmat)..., count(fes),
        nalldofs(dchi),
        nalldofs(dchi),
    )
    for i in eachindex(fes) # Loop over elements
        gathervalues_asmat!(geom0, ecoords, fes.conn[i])
        _centroid!(centroid, ecoords)
        _compute_J!(J0, ecoords)
        _e_g!(E_G, J0)
        _ecoords_e!(ecoords_e, J0, E_G)
        gradN_e, Ae = _gradN_e_Ae!(gradN_e, ecoords_e)
        t = self.integdomain.otherdimension(centroid, fes.conn[i], ipc)
        # Construct the Stiffness Matrix
        fill!(elmat, 0.0) # Initialize element matrix
        _Bmmat!(Bm, gradN_e)
        add_btdb_ut_only!(elmat, Bm, t * Ae, Dps, DpsBmb)
        _Bbmat!(Bb, gradN_e)
        add_btdb_ut_only!(elmat, Bb, (t^3) / 12 * Ae, Dps, DpsBmb)
        h = sqrt(2*Ae) 
        if transv_shear_formulation == __TRANSV_SHEAR_FORMULATION_AVERAGE_K
            for o in [(1, 2, 3), (2, 3, 1), (3, 1, 2)]
                Bs .= 0.0
                _add_Bsmat_o!(Bs, ecoords_e, Ae, o)
                add_btdb_ut_only!(
                    elmat,
                    Bs,
                    t * stab_fun(t, h) * Ae / 3,
                    Dt,
                    DtBs,
                )
            end
        else
            _Bsmat!(Bs, ecoords_e, Ae)
            add_btdb_ut_only!(
                elmat,
                Bs,
                t * stab_fun(t, h) * Ae,
                Dt,
                DtBs,
            )
        end
        # Complete the elementwise matrix by filling in the lower triangle
        complete_lt!(elmat)
        # Transformation from the nodal (A) to the element (E) basis
        _nodal_triads_e!(A_Es, nvalid, E_G, normals, normal_valid, fes.conn[i])
        _transfmat_a_to_e!(__NN, __NDOF, T, A_Es, gradN_e)
        transformwith(elmat, T)
        # Bending diagonal stiffness coefficients
        kavg =
            mean((
                elmat[4, 4],
                elmat[10, 10],
                elmat[16, 16],
                elmat[5, 5],
                elmat[11, 11],
                elmat[17, 17],
            )) * drilling_stiffness_scale
            # Add the artificial drilling stiffness in the nodal basis, but only
            # if the nodal normal is valid. 
        nvalid[1] && (elmat[6, 6] += kavg)
        nvalid[2] && (elmat[12, 12] += kavg)
        nvalid[3] && (elmat[18, 18] += kavg)
        # Transform from global (G) into the nodal (A) basis
        _transfmat_g_to_a!(T, A_Es, E_G)
        transformwith(elmat, T)
        # Assembly
        gatherdofnums!(dchi, dofnums, fes.conn[i])
        assemble!(assembler, elmat, dofnums, dofnums)
    end # Loop over elements
    return makematrix!(assembler)
end

function stiffness(
    self::FEMMShellT3FF,
    geom0::NodalField{FFlt},
    u1::NodalField{TI},
    Rfield1::NodalField{TI},
    dchi::NodalField{TI},
) where {TI<:Number}
    assembler = SysmatAssemblerSparseSymm()
    return stiffness(self, assembler, geom0, u1, Rfield1, dchi)
end


"""
    mass(self::FEMMShellT3FF,  assembler::A,  geom::NodalField{FFlt}, dchi::NodalField{TI}) where {A<:AbstractSysmatAssembler, TI<:Number}

Compute the diagonal (lumped) mass matrix.

The mass matrix can be expected to be non-singular.
"""
function mass(
    self::FEMMShellT3FF,
    assembler::A,
    geom0::NodalField{FFlt},
    dchi::NodalField{TI},
) where {A<:AbstractSysmatAssembler,TI<:Number}
    @assert self._associatedgeometry == true
    fes = self.integdomain.fes
    FT = _number_type(self)
    centroid, J0 = _loc(FT), _J(FT)
    ecoords = _ecoords(__NN, FT)
    dofnums = _dofnums(__NN, __NDOF, eltype(dchi.dofnums)) 
    ecoords_e, gradN_e = _ecoords_e(__NN, FT), _gradN_e(__NN, FT)
    E_G = _E_G(FT)
    elmat = _elmat(__NN, __NDOF, FT)
    rho = massdensity(self.material) # mass density
    npe = nodesperelem(fes)
    ipc = [(1.0 / 3) (1.0 / 3)]
    startassembly!(
        assembler,
        size(elmat)..., count(fes),
        nalldofs(dchi),
        nalldofs(dchi),
    )
    for i in eachindex(fes) # Loop over elements
        gathervalues_asmat!(geom0, ecoords, fes.conn[i])
        _centroid!(centroid, ecoords)
        _compute_J!(J0, ecoords)
        _e_g!(E_G, J0)
        _ecoords_e!(ecoords_e, J0, E_G)
        gradN_e, Ae = _gradN_e_Ae!(gradN_e, ecoords_e)
        # Compute the translational and rotational masses corresponding to nodes
        t = self.integdomain.otherdimension(centroid, fes.conn[i], ipc)
        tmass = rho * (t * Ae) / 3
        rmass = rho * (t^3 / 12 * Ae) / 3
        # Fill the elementwise matrix in the global basis.
        fill!(elmat, 0.0) # Initialize element matrix
        for k = 1:npe
            # Translation degrees of freedom
            for d = 1:3
                c = (k - 1) * __NDOF + d
                elmat[c, c] += tmass
            end
            # Bending degrees of freedom
            for d = 4:6
                c = (k - 1) * __NDOF + d
                elmat[c, c] += rmass
            end
        end
        # Assemble
        gatherdofnums!(dchi, dofnums, fes.conn[i])# retrieve degrees of freedom
        assemble!(assembler, elmat, dofnums, dofnums)# assemble symmetric matrix
    end # Loop over elements
    return makematrix!(assembler)
end

function mass(
    self::FEMMShellT3FF,
    geom::NodalField{FFlt},
    u::NodalField{TI},
) where {TI<:Number}
    assembler = SysmatAssemblerSparseSymm()
    return mass(self, assembler, geom, u)
end


"""
    inspectintegpoints(self::AbstractFEMMDeforLinear,
      geom::NodalField{FFlt},  u::NodalField{TI},
      dT::NodalField{FFlt},
      felist::FIntVec,
      inspector::F,  idat, quantity=:Cauchy;
      context...) where {TI<:Number, F<:Function}

Inspect integration point quantities.

- `geom` - reference geometry field
- `u` - displacement+rotation field
- `dT` - temperature difference field
- `felist` - indexes of the finite elements that are to be inspected:
     The fes to be included are: `fes[felist]`.
- `context`    - structure: see the update!() method of the material.
- `inspector` - function with the signature
        `idat = inspector(idat, j, conn, x, out, loc);`
   where
    `idat` - a structure or an array that the inspector may
           use to maintain some state,  for instance minimum or maximum of
           stress, `j` is the element number, `conn` is the element connectivity,
           `out` is the output of the update!() method,  `loc` is the location
           of the integration point in the *reference* configuration.
### Return
The updated inspector data is returned.
"""
function inspectintegpoints(
    self::FEMMShellT3FF,
    geom0::NodalField{FFlt},
    u::NodalField{TI},
    dT::NodalField{FFlt},
    felist::FIntVec,
    inspector::F,
    idat,
    quantity = :Cauchy;
    context...,
) where {TI<:Number,F<:Function}
    @assert self._associatedgeometry == true
    fes = self.integdomain.fes
    label = self.integdomain.fes.label
    normals, normal_valid = self._normals, self._normal_valid
    FT = _number_type(self)
    centroid, J0 = _loc(FT), _J(FT)
    ecoords, ecoords_e, gradN_e = _ecoords(__NN, FT), _ecoords_e(__NN, FT), _gradN_e(__NN, FT)
    E_G, A_Es, nvalid = _E_G(FT), _A_Es(__NN, FT), _nvalid(__NN)
    T = _T(__NN, __NDOF, FT)
    edisp = _edisp(__NN, __NDOF, FT)
    _nodal_triads_e! = _NodalTriadsE(FT)
    _transfmat_g_to_a! = _TransfmatGToA(__NN, __NDOF, FT)
    Bm, Bb, Bs, DpsBmb, DtBs = _Bs(__NN, __NDOF, FT)
    lla = Layup2ElementAngle()
    Dps, Dt = _shell_material_stiffness(self.material)
    scf = 5 / 6  # shear correction factor
    Dt .*= scf
    ipc = [(1.0 / 3) (1.0 / 3)]
    stab_fun = self.stab_fun
    edisp_e = deepcopy(edisp)
    edisp_n = deepcopy(edisp_e)
    out = fill(0.0, 3)
    o2_e = fill(0.0, 2, 2)
    # Sort out  the output requirements
    outputcsys = self.mcsys # default: report the stresses in the material coord system
    for apair in pairs(context)
        sy, val = apair
        if sy == :outputcsys
            outputcsys = val
        end
    end
    BENDING_MOMENT, TRANSVERSE_SHEAR, MEMBRANE_FORCE = 1, 2, 3
    quant = BENDING_MOMENT
    if quantity == :bending || quantity == :moment || quantity == :bending_moment
        quant = BENDING_MOMENT
    end
    if quantity == :transverse_shear || quantity == :transverse || quantity == :shear
        quant = TRANSVERSE_SHEAR
    end
    if quantity == :membrane_force || quantity == :membrane
        quant = MEMBRANE_FORCE
    end
    # Loop over  all the elements and all the quadrature points within them
    for ilist in eachindex(felist) # Loop over elements
        i = felist[ilist]
        gathervalues_asmat!(geom0, ecoords, fes.conn[i])
        gathervalues_asvec!(u, edisp, fes.conn[i])
        _centroid!(centroid, ecoords)
        _compute_J!(J0, ecoords)
        _e_g!(E_G, J0)
        _ecoords_e!(ecoords_e, J0, E_G)
        gradN_e, Ae = _gradN_e_Ae!(gradN_e, ecoords_e)
        t = self.integdomain.otherdimension(centroid, fes.conn[i], ipc)
        # Establish nodal triads
        _nodal_triads_e!(A_Es, nvalid, E_G, normals, normal_valid, fes.conn[i])
        # Transform from global into nodal coordinates
        _transfmat_g_to_a!(T, A_Es, E_G)
        mul!(edisp_n, T, edisp)
        # Now treat the transformation from the nodal to the element triad
        _transfmat_a_to_e!(__NN, __NDOF, T, A_Es, gradN_e)
        # Transform the nodal vector into the elementwise coordinates
        mul!(edisp_e, T, edisp_n)
        updatecsmat!(outputcsys, centroid, J0, i, 0)
        if dot(view(csmat(outputcsys), :, 3), view(E_G, :, 3)) < 0.95
            @warn "Coordinate systems mismatched?"
        end
        ocsm, ocsn = lla(E_G, csmat(outputcsys))
        o2_e[1, 1] = o2_e[2, 2] = ocsm
        o2_e[1, 2] = ocsn
        o2_e[2, 1] = -ocsn
        # Compute the Requested Quantity
        if quant == BENDING_MOMENT
            _Bbmat!(Bb, gradN_e)
            kurv = Bb * edisp_e
            mom = ((t^3) / 12) * Dps * kurv
            m = [mom[1] mom[3]; mom[3] mom[2]]
            mo = o2_e' * m * o2_e
            out[:] .= mo[1, 1], mo[2, 2], mo[1, 2]
        end
        if quant == MEMBRANE_FORCE
            _Bmmat!(Bm, gradN_e)
            strn = Bm * edisp_e
            frc = (t) * Dps * strn
            f = [frc[1] frc[3]; frc[3] frc[2]]
            fo = o2_e' * f * o2_e
            out[:] .= fo[1, 1], fo[2, 2], fo[1, 2]
            # @infiltrate
        end
        if quant == TRANSVERSE_SHEAR
            _Bsmat!(Bs, ecoords_e, Ae)
            h = sqrt(2 * Ae)
            shr = Bs * edisp_e
            frc = t * stab_fun(t, h) * Dt * shr
            # frc = ((t^3 / (t^2 + stab_fun * 2 * Ae))) * Dt * shr
            fo = o2_e' * frc
            out[1:2] .= fo[1], fo[2]
        end
        # Call the inspector
        idat = inspector(idat, i, fes.conn[i], ecoords, out, centroid)
        # end # Loop over quadrature points
    end # Loop over elements
    return idat # return the updated inspector data
end

function inspectintegpoints(
    self::FEMMShellT3FF,
    geom::NodalField{FFlt},
    u::NodalField{TI},
    felist::FIntVec,
    inspector::F,
    idat,
    quantity = :Cauchy;
    context...,
) where {TI<:Number,F<:Function}
    dT = NodalField(fill(zero(FFlt), nnodes(geom), 1)) # zero difference in temperature
    return inspectintegpoints(
        self,
        geom,
        u,
        dT,
        felist,
        inspector,
        idat,
        quantity;
        context...,
    )
end


end # module
