function N = neumann3DCurv(k, X, Y, Z, b)
% Returns a three-dimensional curvilinear mimetic Neumann boundary operator
%
% Parameters:
%                k : Order of accuracy
%                X : x-coordinates (physical) of meshgrid
%                Y : y-coordinates (physical) of meshgrid
%                Z : z-coordinates (physical) of meshgrid
%                b : (Optional) Neumann coefficient. Default: 1
%
% The grid needs at least 2k+2 nodes along each axis, that is 2k+1 cells,
% the least that div takes.
%
% For an n by m by o nodal grid, N takes a scalar field given at the
% (m+1)(n+1)(o+1) centers (see grid3DCurv) and returns b times its
% derivative along the outward normal at the boundary points; the other
% rows are left empty. It goes with lap3DCurv as robinBC3D goes with lap3D:
%
%      L = lap3DCurv(k, X, Y, Z) + neumann3DCurv(k, X, Y, Z, b);
%
% and for a condition of Robin's type, a*f + b*df/dn, add
% robinBC3D(k, m-1, 1, n-1, 1, o-1, 1, a, 0) to it.
%
% The normal is that of the boundary itself, whichever way it is turned:
% along grad(xi), grad(eta) or grad(zeta). As in robinBC3D, the edges and
% the corners belong to the zeta-boundaries first and to the eta-boundaries
% next.
%
% See neumann2DCurv for how the gradient at a boundary point is found. N is
% exact for linear fields on any grid, and on a Cartesian grid it reduces
% to robinBC3D(k, m-1, dx, n-1, dy, o-1, dz, 0, b).

    assert(isscalar(k), ['neumann3DCurv no longer takes the gradient: ' ...
                            'call it as neumann3DCurv(k, X, Y, Z, b)']);
    assert(ndims(X) == 3 && isequal(size(X), size(Y), size(Z)), ...
                         'X, Y and Z must be 3-D arrays of the same size');

    if nargin < 5
        b = 1;
    end

    % Number of nodes along eta, xi and zeta
    [n, m, o] = size(X);

    % Where the scalar field lives. The grid is first moved to its centroid
    % (see grad3DCurv)
    [Xc, Yc, Zc] = grid3DCurv(k, X-mean(X(:)), Y-mean(Y(:)), Z-mean(Z(:)));
    x = {mole_column(Xc), mole_column(Yc), mole_column(Zc)};

    % Derivative along a line of centers, at the centers themselves: the
    % boundary rows of the mimetic gradient at its two ends, and in between
    % a derivative that does not read them
    a = curvOperators1D(k, m-1);
    c = curvOperators1D(k, n-1);
    d = curvOperators1D(k, o-1);
    Ae = [a.G(1, :); a.Tb; a.G(end, :)];
    An = [c.G(1, :); c.Tb; c.G(end, :)];
    Ac = [d.G(1, :); d.Tb; d.G(end, :)];

    % d/dxi, d/deta and d/dzeta at the centers
    F = {kron(speye(o+1), kron(speye(n+1), Ae)), ...
         kron(speye(o+1), kron(An, speye(m+1))), ...
         kron(Ac, kron(speye(n+1), speye(m+1)))};

    % Boundary points: -1 where the outward normal runs against the axis,
    % 1 where it runs along it
    [I, J, K] = ndgrid(1 : m+1, 1 : n+1, 1 : o+1);
    sc = (K(:) == o+1)-(K(:) == 1);
    sn = ((J(:) == n+1)-(J(:) == 1)).*(sc == 0);
    se = ((I(:) == m+1)-(I(:) == 1)).*(sc == 0).*(sn == 0);
    rows = (se ~= 0) | (sn ~= 0) | (sc ~= 0);

    % Tangent vectors r_xi, r_eta and r_zeta
    r = cell(3, 3);
    for j = 1 : 3
        for i = 1 : 3
            r{i, j} = curvMetric(F{j}, x{i});
        end
    end

    % Outward normal: J*grad(xi) = r_eta x r_zeta,
    % J*grad(eta) = r_zeta x r_xi and J*grad(zeta) = r_xi x r_eta, normalized
    nrm = cell(1, 3);
    vol = zeros(size(se));
    for i = 1 : 3
        i1 = mod(i, 3)+1;
        i2 = mod(i+1, 3)+1;
        ge = r{i1, 2}.*r{i2, 3}-r{i2, 2}.*r{i1, 3};
        gn = r{i1, 3}.*r{i2, 1}-r{i2, 3}.*r{i1, 1};
        gc = r{i1, 1}.*r{i2, 2}-r{i2, 1}.*r{i1, 2};
        nrm{i} = se.*ge+sn.*gn+sc.*gc;
        vol = vol+r{i, 1}.*ge;
    end
    len = sqrt(nrm{1}.^2+nrm{2}.^2+nrm{3}.^2);
    % Handedness of the grid, a property of the whole of it
    s = sign(sum(vol));
    assert(s ~= 0 && all(len(rows) > 0), ...
           'The grid is degenerate: its Jacobian vanishes at some points.');
    for i = 1 : 3
        nrm{i}(rows) = s*nrm{i}(rows)./len(rows);
    end

    % Derivative along the normal
    N = b*curvChainRule(F, x, nrm, rows);
end

function x = mole_column(X)
% Flattens a field laid out like meshgrid, with xi running fastest
    x = reshape(permute(X, [2 1 3]), [], 1);
end
