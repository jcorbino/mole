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
% The normal is that of the boundary itself, whichever way it is turned.
% At the center of a boundary face the row is the flux of the gradient
% across that face, the very one that lap3DCurv takes the divergence of
% (see curvFlux3D), over the area of the face: see neumann2DCurv.
%
% As in robinBC3D, the edges and the corners belong to the
% zeta-boundaries first and to the eta-boundaries next: their rows hold
% the derivative along the normal of that boundary. No face of the grid
% ends there, so the gradient comes from the chain rule (see
% curvChainRule): across the boundary with the one-sided stencil of the
% mimetic gradient, and along it from the values on that boundary, leaving
% out the edge or the corner itself in the directions that end there (see
% neumann2DCurv for why). The normal takes its sense from the face of the
% grid next to the point, as it does from an edge in neumann2DCurv.
%
% N is exact for linear fields on any grid, and on a Cartesian grid it
% reduces to robinBC3D(k, m-1, dx, n-1, dy, o-1, dz, 0, b).

    assert(isscalar(k), ['neumann3DCurv no longer takes the gradient: ' ...
                            'call it as neumann3DCurv(k, X, Y, Z, b)']);

    if nargin < 5
        b = 1;
    end

    f = curvFlux3D(k, X, Y, Z);
    m = f.m;
    n = f.n;
    o = f.o;
    M = (m+1)*(n+1)*(o+1);

    % Indices of the centers and of the u-, v- and w-faces
    c = reshape(1 : M, m+1, n+1, o+1);
    u = reshape(1 : m*(n-1)*(o-1), m, n-1, o-1);
    v = reshape(1 : (m-1)*n*(o-1), m-1, n, o-1);
    w = reshape(1 : (m-1)*(n-1)*o, m-1, n-1, o);

    % Outward flux across the boundary faces, over their area: the area
    % vectors point along xi, eta and zeta on a right-handed grid, against
    % them on a left-handed one
    N = mole_flux(c(1, 2:end-1, 2:end-1), c(end, 2:end-1, 2:end-1), ...
                  u(1, :, :), u(end, :, :), f.au, f.s, M)*f.Fu ...
       +mole_flux(c(2:end-1, 1, 2:end-1), c(2:end-1, end, 2:end-1), ...
                  v(:, 1, :), v(:, end, :), f.av, f.s, M)*f.Fv ...
       +mole_flux(c(2:end-1, 2:end-1, 1), c(2:end-1, 2:end-1, end), ...
                  w(:, :, 1), w(:, :, end), f.aw, f.s, M)*f.Fw;

    % Edges and corners. Along a line of centers the derivative is Tb
    % between the two ends of the line and Tc at them; across a boundary
    % it is the one-sided row of the mimetic gradient
    Te = [f.a.Tc(1, :); f.a.Tb; f.a.Tc(2, :)];
    Tn = [f.b.Tc(1, :); f.b.Tb; f.b.Tc(2, :)];
    Tc = [f.c.Tc(1, :); f.c.Tb; f.c.Tc(2, :)];
    Gn = sparse(n+1, n+1);
    Gn([1 end], :) = f.b.G([1 end], :);
    Gc = sparse(o+1, o+1);
    Gc([1 end], :) = f.c.G([1 end], :);
    Ia = speye(m+1);
    Ib = speye(n+1);
    Ic = speye(o+1);

    % -1 where the outward normal of the boundary that a point belongs to
    % runs against the axis, 1 where it runs along it
    [I, J, K] = ndgrid(1 : m+1, 1 : n+1, 1 : o+1);
    sc = (K(:) == o+1)-(K(:) == 1);
    sn = ((J(:) == n+1)-(J(:) == 1)).*(sc == 0);
    ends = I(:) == 1 | I(:) == m+1;

    % The normals take their sense from the face of the grid next to the
    % point (see mole_normal): along an axis, the edge of that face is the
    % difference of its two nodes (E), taken at their mean (A) along the
    % other axis of the boundary and at the node on the boundary (B)
    % across it
    x = {mole_column(X), mole_column(Y), mole_column(Z)};
    Ea = mole_edge(m);
    Eb = mole_edge(n);
    Ec = mole_edge(o);
    Aa = abs(Ea)/2;
    Ab = abs(Eb)/2;
    Ac = abs(Ec)/2;
    Bb = sparse([1 n+1], [1 n], 1, n+1, n);
    Bc = sparse([1 o+1], [1 o], 1, o+1, o);

    % On the zeta-boundaries, the points with xi or eta at one of its ends
    F = {kron(Ic, kron(Ib, Te)), kron(Ic, kron(Tn, Ia)), ...
         kron(Gc, kron(Ib, Ia))};
    a = mole_cross(kron(Bc, kron(Ab, Ea)), kron(Bc, kron(Eb, Aa)), x);
    N = N+mole_normal(F, f.xc, 3, f.s*sc, ...
                      sc ~= 0 & (ends | J(:) == 1 | J(:) == n+1), a);

    % On the eta-boundaries, those with xi at one of its ends
    F = {kron(Ic, kron(Ib, Te)), kron(Ic, kron(Gn, Ia)), ...
         kron(Tc, kron(Ib, Ia))};
    a = mole_cross(kron(Ec, kron(Bb, Aa)), kron(Ac, kron(Bb, Ea)), x);
    N = N+mole_normal(F, f.xc, 2, f.s*sn, sn ~= 0 & ends, a);

    N = b*N;
end

function E = mole_flux(first, last, low, high, a, s, M)
% Returns the operator that takes the fluxes across the faces staggered
% along one axis to the outward flux per unit area at the centers of the
% boundary faces: first and last are the indices of those centers on the
% two boundaries of that axis, low and high those of their faces, and a
% the area vectors
    area = sqrt(a{1}.^2+a{2}.^2+a{3}.^2);
    low = low(:);
    high = high(:);
    E = sparse([first(:); last(:)], [low; high], ...
               s*[-1./area(low); 1./area(high)], M, numel(area));
end

function N = mole_normal(F, x, axis, sgn, rows, a)
% Returns the derivative along the normal of the boundaries of a logical
% axis at the given rows, by the chain rule on the derivatives F along the
% three logical axes. sgn makes the normal the outward one, and a is the
% area vector of the face of the grid next to each point: the cross
% product of its edges along the two axes after that one
    r = cell(3, 3);
    for j = 1 : 3
        for i = 1 : 3
            r{i, j} = curvMetric(F{j}, x{i});
        end
    end

    % J*grad of the axis: the cross product of the derivatives of the
    % position along the other two
    j1 = mod(axis, 3)+1;
    j2 = mod(axis+1, 3)+1;
    nrm = cell(1, 3);
    for i = 1 : 3
        i1 = mod(i, 3)+1;
        i2 = mod(i+1, 3)+1;
        nrm{i} = r{i1, j1}.*r{i2, j2}-r{i2, j1}.*r{i1, j2};
    end

    % Those derivatives are tangents of the boundary, and at the ends of a
    % line they are extrapolations (Tc): where the nodes are uneven they
    % can come out reversed, which would turn the normal inward. It takes
    % its sense from the face of the grid next to the point
    sgn = sgn.*(1-2*(nrm{1}.*a{1}+nrm{2}.*a{2}+nrm{3}.*a{3} < 0));
    for i = 1 : 3
        nrm{i} = sgn.*nrm{i};
    end
    len = sqrt(nrm{1}.^2+nrm{2}.^2+nrm{3}.^2);
    assert(all(len(rows) > 0), ...
           'The grid is degenerate: its Jacobian vanishes at some points.');
    for i = 1 : 3
        nrm{i}(rows) = nrm{i}(rows)./len(rows);
    end

    N = curvChainRule(F, x, nrm, rows);
end

function x = mole_column(X)
% Flattens a field laid out like meshgrid, with xi running fastest
    x = reshape(permute(X, [2 1 3]), [], 1);
end

function E = mole_edge(m)
% Returns the (m+1) by m matrix that takes the m nodes of an axis to the
% edge next to each of its m+1 centers: the difference between the two
% nodes at its ends. A center between two nodes lies on its edge, and the
% first and the last one are the nodes at the two ends of the axis
    lo = min(max((1 : m+1)-1, 1), m-1);
    E = sparse([1 : m+1, 1 : m+1], [lo, lo+1], ...
               [-ones(1, m+1), ones(1, m+1)], m+1, m);
end

function a = mole_cross(E1, E2, x)
% Returns the cross product of the vectors that E1 and E2 give from the
% three Cartesian coordinates x of the nodes
    a = cell(1, 3);
    for i = 1 : 3
        i1 = mod(i, 3)+1;
        i2 = mod(i+1, 3)+1;
        a{i} = (E1*x{i1}).*(E2*x{i2})-(E1*x{i2}).*(E2*x{i1});
    end
end
