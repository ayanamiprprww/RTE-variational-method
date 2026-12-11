using Ferrite
using SparseArrays
using Test
using Plots

ncell_x = 8
ncell_θ = 8

grid_x = generate_grid(Triangle, (ncell_x, ncell_x))
grid_θ = generate_grid(Line, (ncell_θ, ), Vec(0., ), Vec(2*π, ))

itp_x = Lagrange{RefTriangle, 1}()
qr_x  = QuadratureRule{RefTriangle}(2)
cell_values_x = CellValues(qr_x, itp_x)

itp_θ = Lagrange{RefLine, 1}()
qr_θ  = QuadratureRule{RefLine}(2)
cell_values_θ = CellValues(qr_θ, itp_θ)


"""
Get the defined facet tags in `grid`
"""
function getfacettags(grid::Grid)
    collect( keys( Ferrite.getfacetsets(grid) ) )
end

"""
Get the facet IDs and the corresponding cell IDs for "facets" in a given facet tag
"""
function getfacetsetids(grid::Grid, tag)
    first( getfacetset(grid, tag) ).idx     # returns(cellid, facetid)
end

"""
Get the IDs of cells on the boundary given `grid`
"""
function boundary_cellids(grid::Grid)
    Set( union(getfacetsetids(grid, "left")[1], getfacetsetids(grid, "right")[1]) )
end

"""
    Get the coordinate of the boundary node in the given 
    boundary facet (specified by `facetidx`) in `grid`
"""
function get_boundary_point(grid::Grid, facetidx::FacetIndex)
    cell_id, facet_id = facetidx.idx
    cell = getcells(grid, cell_id)
    cell_facets = Ferrite.facets(cell)  # facets given in node ids
    boundary_node_id = cell_facets[facet_id][1]
    (boundary_node_id, get_node_coordinate(grid, boundary_node_id)[1])
end
