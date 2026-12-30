function L = lap2DCurv(k, X, Y)
% Returns a two-dimensional curvilinear mimetic Laplacian operator
%
% Parameters:
%                k : Order of accuracy
%                X : x-coordinates (physical) of meshgrid
%                Y : y-coordinates (physical) of meshgrid
%
% The grid needs at least 2k+2 nodes along each axis, that is 2k+1 cells,
% the least that div takes. As with the non-uniform operators, the slope of
% its stretching must not be zero at a wall, as it is with cosine
% clustering: see gradNonUniform. The centers to check are those that
% grid2DCurv gives.
%
% For an n by m nodal grid, L takes a scalar field given at the (m+1)(n+1)
% centers and returns its Laplacian at the cell centers. grid2DCurv gives
% the coordinates of those points; the field should be sampled there. As
% with lap2D, the rows of the boundary points are left empty, for a
% boundary operator such as robinBC2D to fill.
%
% L is the divergence of the gradient in conservative form,
%
%      lap(f) = (d(a_xi . grad f)/dxi + d(a_eta . grad f)/deta)/J
%
% where a_xi = (y_eta, -x_eta) and a_eta = (-y_xi, x_xi) are the area
% vectors of the faces and J is the area of the cell. Each face carries the
% flux across itself, so the two derivatives are the mimetic divergence
% along the axis the face is staggered on, and nothing else.
%
% This is what sets L apart from div2DCurv*grad2DCurv, which it replaces.
% Those two exchange the Cartesian components of the gradient: the
% x-derivative on the u-faces and the y-derivative on the v-faces. Where
% the grid is turned by 90 degrees from the axes a u-face receives the
% derivative along itself and none of the flux across it, the product is
% left with wide stencils only, and it is close to singular. L is as
% compact as lap2D whichever way the grid is turned.
%
% The gradient at a face is that of grad2DCurv, both components of it (see
% curvChainRule), so L vanishes on linear fields on any grid. The area
% vectors come from the nodes, which makes the discrete surface of every
% cell closed. On a Cartesian grid L reduces to lap2D.
%
% The fluxes, the divergences and the areas come from curvFlux2D, which
% neumann2DCurv shares: the normal derivative that it prescribes on the
% boundary is the flux that L takes the divergence of.

    f = curvFlux2D(k, X, Y);

    w = zeros(size(f.J));
    w(f.cells) = 1./f.J(f.cells);

    % Final 2D curvilinear mimetic Laplacian operator
    L = spdiags(w, 0, numel(w), numel(w))*(f.De*f.Fu+f.Dn*f.Fv);
end
