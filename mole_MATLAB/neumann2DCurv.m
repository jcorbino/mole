function N = neumann2DCurv(k, X, Y, b)
% Returns a two-dimensional curvilinear mimetic Neumann boundary operator
%
% Parameters:
%                k : Order of accuracy
%                X : x-coordinates (physical) of meshgrid
%                Y : y-coordinates (physical) of meshgrid
%                b : (Optional) Neumann coefficient. Default: 1
%
% The grid needs at least 2k+2 nodes along each axis, that is 2k+1 cells,
% the least that div takes.
%
% For an n by m nodal grid, N takes a scalar field given at the (m+1)(n+1)
% centers (see grid2DCurv) and returns b times its derivative along the
% outward normal at the boundary points; the other rows are left empty. It
% goes with lap2DCurv as robinBC2D goes with lap2D:
%
%      L = lap2DCurv(k, X, Y) + neumann2DCurv(k, X, Y, b);
%
% and for a condition of Robin's type, a*f + b*df/dn, add
% robinBC2D(k, m-1, 1, n-1, 1, a, 0) to it.
%
% The normal is that of the boundary itself, whichever way it is turned:
% on the xi-boundaries it is along grad(xi), on the eta-boundaries along
% grad(eta). As in robinBC2D, the four corners belong to the
% eta-boundaries.
%
% The gradient at a boundary point comes from the chain rule (see
% curvChainRule). Across the boundary the field is differentiated with the
% one-sided boundary stencil of the mimetic gradient; along it, with the
% values on the boundary alone. The metrics are those same operators
% applied to the coordinates of the centers, so N is exact for linear
% fields on any grid. On a Cartesian grid N reduces to
% robinBC2D(k, m-1, dx, n-1, dy, 0, b).

    assert(isscalar(k), ['neumann2DCurv no longer takes the gradient: ' ...
                               'call it as neumann2DCurv(k, X, Y, b)']);
    assert(ismatrix(X) && isequal(size(X), size(Y)), ...
                                   'X and Y must be matrices of the same size');

    if nargin < 4
        b = 1;
    end

    % Number of nodes along eta and along xi
    [n, m] = size(X);

    % Where the scalar field lives. The grid is first moved to its centroid
    % (see grad2DCurv)
    [Xc, Yc] = grid2DCurv(k, X-mean(X(:)), Y-mean(Y(:)));
    x = {reshape(Xc', [], 1), reshape(Yc', [], 1)};

    % Derivative along a line of centers, at the centers themselves: the
    % boundary rows of the mimetic gradient at its two ends, and in between
    % a derivative that does not read them
    a = curvOperators1D(k, m-1);
    c = curvOperators1D(k, n-1);
    Ae = [a.G(1, :); a.Tb; a.G(end, :)];
    An = [c.G(1, :); c.Tb; c.G(end, :)];

    % d/dxi and d/deta at the centers
    Fe = kron(speye(n+1), Ae);
    Fn = kron(An, speye(m+1));

    % Boundary points: -1 where the outward normal runs against the axis,
    % 1 where it runs along it
    [I, J] = ndgrid(1 : m+1, 1 : n+1);
    se = (J(:) == n+1)-(J(:) == 1);
    sx = ((I(:) == m+1)-(I(:) == 1)).*(se == 0);

    % Metrics
    xe = curvMetric(Fe, x{1});
    xn = curvMetric(Fn, x{1});
    ye = curvMetric(Fe, x{2});
    yn = curvMetric(Fn, x{2});
    % Handedness of the grid, a property of the whole of it
    s = sign(sum(xe.*yn-xn.*ye));

    % Outward normal: J*grad(xi) = (y_eta, -x_eta) and
    % J*grad(eta) = (-y_xi, x_xi), normalized
    nx = s*(sx.*yn-se.*ye);
    ny = s*(se.*xe-sx.*xn);
    len = hypot(nx, ny);
    rows = (sx ~= 0) | (se ~= 0);
    assert(s ~= 0 && all(len(rows) > 0), ...
           'The grid is degenerate: its Jacobian vanishes at some points.');
    nx(rows) = nx(rows)./len(rows);
    ny(rows) = ny(rows)./len(rows);

    % Derivative along the normal
    N = b*curvChainRule({Fe, Fn}, x, {nx, ny}, rows);
end
