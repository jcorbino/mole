function L = lap2DCurv(k, X, Y)
% Returns a two-dimensional curvilinear mimetic Laplacian operator
%
% Parameters:
%                k : Order of accuracy
%                X : x-coordinates (physical) of meshgrid
%                Y : y-coordinates (physical) of meshgrid
%
% The grid needs at least 2k+2 nodes along each axis, that is 2k+1 cells,
% the least that div takes.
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

    assert(ismatrix(X) && isequal(size(X), size(Y)), ...
                                   'X and Y must be matrices of the same size');

    % Number of nodes along eta and along xi
    [n, m] = size(X);

    % The grid is first moved to its centroid (see grad2DCurv)
    X = X-mean(X(:));
    Y = Y-mean(Y(:));
    [Xc, Yc, Xu, Yu, Xv, Yv] = grid2DCurv(k, X, Y);

    % Coordinates of the nodes, of the centers and of the faces
    x = {mole_column(X), mole_column(Y)};
    xc = {mole_column(Xc), mole_column(Yc)};
    xu = {mole_column(Xu), mole_column(Yu)};
    xv = {mole_column(Xv), mole_column(Yv)};

    % One-dimensional operators along xi and along eta
    a = curvOperators1D(k, m-1);
    b = curvOperators1D(k, n-1);

    % d/dxi and d/deta of the field at the u-faces and at the v-faces
    Ue = kron(b.S, a.G);
    Un = kron(b.Tg, a.Ig)+kron(b.Tb, a.Ib);
    Ve = kron(b.Ig, a.Tg)+kron(b.Ib, a.Tb);
    Vn = kron(b.G, a.S);

    % Area vectors of the faces: the edge between the two nodes of a face,
    % turned by 90 degrees
    Tu = kron(b.S*b.D, speye(m));
    Tv = kron(speye(n), a.S*a.D);
    au = {curvMetric(Tu, x{2}), -curvMetric(Tu, x{1})};
    av = {-curvMetric(Tv, x{2}), curvMetric(Tv, x{1})};

    % Flux of the gradient across the faces
    Fu = curvChainRule({Ue, Un}, xc, au);
    Fv = curvChainRule({Ve, Vn}, xc, av);

    % Mimetic divergence along xi and along eta
    De = kron(b.S', a.D);
    Dn = kron(b.D, a.S');

    % Rows of the cell centers
    cells = false(m+1, n+1);
    cells(2:end-1, 2:end-1) = true;
    cells = cells(:);

    % Area of the cells, from the divergence of the position vector
    J = (De*(au{1}.*xu{1}+au{2}.*xu{2})+Dn*(av{1}.*xv{1}+av{2}.*xv{2}))/2;
    assert(all(isfinite(J(cells))) && all(J(cells) ~= 0), ...
           'The grid is degenerate: its Jacobian vanishes at some points.');

    w = zeros(size(J));
    w(cells) = 1./J(cells);

    % Final 2D curvilinear mimetic Laplacian operator
    L = spdiags(w, 0, numel(w), numel(w))*(De*Fu+Dn*Fv);
end

function x = mole_column(X)
% Flattens a field laid out like meshgrid, with xi running fastest
    x = reshape(X', [], 1);
end
