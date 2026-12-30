function L = lap3DCurv(k, X, Y, Z)
% Returns a three-dimensional curvilinear mimetic Laplacian operator
%
% Parameters:
%                k : Order of accuracy
%                X : x-coordinates (physical) of meshgrid
%                Y : y-coordinates (physical) of meshgrid
%                Z : z-coordinates (physical) of meshgrid
%
% The grid needs at least 2k+2 nodes along each axis, that is 2k+1 cells,
% the least that div takes. As with the non-uniform operators, the slope of
% its stretching must not be zero at a wall, as it is with cosine
% clustering: see gradNonUniform. The centers to check are those that
% grid3DCurv gives.
%
% For an n by m by o nodal grid, L takes a scalar field given at the
% (m+1)(n+1)(o+1) centers and returns its Laplacian at the cell centers.
% grid3DCurv gives the coordinates of those points; the field should be
% sampled there. As with lap3D, the rows of the boundary points are left
% empty, for a boundary operator such as robinBC3D to fill.
%
% L is the divergence of the gradient in conservative form,
%
%      lap(f) = (d(a_xi . grad f)/dxi + d(a_eta . grad f)/deta
%                                     + d(a_zeta . grad f)/dzeta)/J
%
% where a_xi = r_eta x r_zeta, a_eta = r_zeta x r_xi and
% a_zeta = r_xi x r_eta are the area vectors of the faces, r = (x, y, z),
% and J is the volume of the cell. See lap2DCurv for why this, and not
% div3DCurv*grad3DCurv, is the operator to solve with: L is as compact as
% lap3D whichever way the grid is turned.
%
% The gradient at a face is that of grad3DCurv, all three components of it
% (see curvChainRule), so L vanishes on linear fields on any grid. The area
% vectors are written as curls of quantities that live on the edges,
%
%      a_xi = d(r_i * dr_j/dzeta)/deta - d(r_i * dr_j/deta)/dzeta, ...
%
% for (i, j) = (y, z), (z, x), (x, y), which makes the discrete surface of
% every cell closed. On a Cartesian grid L reduces to lap3D.
%
% The fluxes, the divergences and the volumes come from curvFlux3D, which
% neumann3DCurv shares: the normal derivative that it prescribes on the
% boundary is the flux that L takes the divergence of.

    f = curvFlux3D(k, X, Y, Z);

    w = zeros(size(f.J));
    w(f.cells) = 1./f.J(f.cells);

    % Final 3D curvilinear mimetic Laplacian operator
    L = spdiags(w, 0, numel(w), numel(w))*(f.De*f.Fu+f.Dn*f.Fv+f.Dc*f.Fw);
end
