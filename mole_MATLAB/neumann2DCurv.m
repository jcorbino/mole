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
% The normal is that of the boundary itself, whichever way it is turned.
% At the midpoint of a boundary edge the row is the flux of the gradient
% across that edge, the very one that lap2DCurv takes the divergence of
% (see curvFlux2D), over the length of the edge. Prescribing the normal
% derivative is then prescribing the flux that enters the boundary cells,
% and the discrete Gauss theorem holds: the Laplacian of a field, added
% over the cells with the weights of weightsQ2DCurv, is its normal
% derivative times the length of the edge, added over the boundary with
% the weights of the mimetic divergence along it (weightsQ at unit step).
%
% As in robinBC2D, the four corners belong to the eta-boundaries: their
% rows hold the derivative along the normal of that boundary. No face of
% the grid ends at a corner, so there the gradient comes from the chain
% rule (see curvChainRule): across the boundary with the one-sided stencil
% of the mimetic gradient, which is the only one that reads the corner,
% and along it from the values next to the corner. Were the corner read
% along the boundary as well, its two coefficients would cancel on a
% skewed grid, and no other row reads a corner. That derivative along the
% boundary is an extrapolation, and on uneven nodes the tangent it gives
% can come out reversed: the normal takes its sense from the edge of the
% grid that ends at the corner.
%
% N is exact for linear fields on any grid, and on a Cartesian grid it
% reduces to robinBC2D(k, m-1, dx, n-1, dy, 0, b).

    assert(isscalar(k), ['neumann2DCurv no longer takes the gradient: ' ...
                               'call it as neumann2DCurv(k, X, Y, b)']);

    if nargin < 4
        b = 1;
    end

    f = curvFlux2D(k, X, Y);
    m = f.m;
    n = f.n;
    M = (m+1)*(n+1);

    % Indices of the centers, of the u-faces and of the v-faces
    c = reshape(1 : M, m+1, n+1);
    u = reshape(1 : m*(n-1), m, n-1);
    v = reshape(1 : (m-1)*n, m-1, n);

    % Outward flux across the boundary faces, over their length: the area
    % vectors point along xi and along eta on a right-handed grid, against
    % them on a left-handed one
    lu = hypot(f.au{1}, f.au{2});
    lv = hypot(f.av{1}, f.av{2});
    west = u(1, :)';
    east = u(end, :)';
    south = v(:, 1);
    north = v(:, end);
    Eu = sparse([c(1, 2:end-1)'; c(end, 2:end-1)'], [west; east], ...
                f.s*[-1./lu(west); 1./lu(east)], M, numel(u));
    Ev = sparse([c(2:end-1, 1); c(2:end-1, end)], [south; north], ...
                f.s*[-1./lv(south); 1./lv(north)], M, numel(v));
    N = Eu*f.Fu+Ev*f.Fv;

    % Corners: d/dxi along the eta-boundary, from the values next to the
    % corner, and d/deta across it
    Ae = sparse(m+1, m+1);
    Ae([1 end], :) = f.a.Tc;
    An = sparse(n+1, n+1);
    An([1 end], :) = f.b.G([1 end], :);
    Fe = kron(speye(n+1), Ae);
    Fn = kron(An, speye(m+1));

    % -1 at the corners of eta = 0, 1 at those of eta = 1
    se = zeros(m+1, n+1);
    se([1 end], 1) = -1;
    se([1 end], end) = 1;
    se = se(:);
    corners = se ~= 0;

    % Tangent of the eta-boundary at the corners
    xe = curvMetric(Fe, f.xc{1});
    ye = curvMetric(Fe, f.xc{2});

    % Tc extrapolates, and where the nodes are uneven the tangent it gives
    % can come out reversed, which would turn the normal inward: its sense
    % is that of the edge of the grid that ends at the corner
    ex = zeros(m+1, n+1);
    ey = zeros(m+1, n+1);
    ex([1 end], [1 end]) = (X([1 end], [2 end])-X([1 end], [1 end-1]))';
    ey([1 end], [1 end]) = (Y([1 end], [2 end])-Y([1 end], [1 end-1]))';
    se = se.*(1-2*(xe.*ex(:)+ye.*ey(:) < 0));

    % Outward normal of the eta-boundary: J*grad(eta) = (-y_xi, x_xi)
    nx = -f.s*se.*ye;
    ny = f.s*se.*xe;
    len = hypot(nx, ny);
    assert(all(len(corners) > 0), ...
           'The grid is degenerate: its Jacobian vanishes at some points.');
    nx(corners) = nx(corners)./len(corners);
    ny(corners) = ny(corners)./len(corners);

    N = b*(N+curvChainRule({Fe, Fn}, f.xc, {nx, ny}, corners));
end
