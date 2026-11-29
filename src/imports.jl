import Base:
    swapcols!,
    swaprows!,
    show

import LinearAlgebra:
    UniformScaling,
    diag,
    diagm,
    det_bareiss

import StaticArrays:
    SVector,
    SMatrix,
    MMatrix,
    StaticVector,
    StaticMatrix,
    @SVector

import RationalPolygons:
    LatticePoint,
    RationalPoint,
    multiplicity,
    vertex_matrix,
    det,
    picard_index,
    gorenstein_index,
    discrepancies,
    log_canonicities,
    log_canonicity,
    Matrix2,
    cls_cone_normal_form,
    hirzebruch_jung,
    degree,
    is_smooth,
    classify_polygons_genus_one,
    euclidean_area,
    number_of_vertices,
    convex_hull,
    contains_in_interior
