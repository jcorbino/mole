function f = curvFlux3D(k, X, Y, Z, fluxes)
% Returns the flux of the gradient across the faces of a three-dimensional
% curvilinear grid, and what else lap3DCurv and neumann3DCurv are made of.
% Internal to the curvilinear mimetic operators
%
% Parameters:
%                k : Order of accuracy
%                X : x-coordinates (physical) of meshgrid
%                Y : y-coordinates (physical) of meshgrid
%                Z : z-coordinates (physical) of meshgrid
%           fluxes : (optional) false to leave Fu, Fv and Fw out: they
%                    take most of the time, and the volumes need none.
%                    Default: true
%
% Returns a struct with fields:
%
%          m, n, o : Number of nodes along xi, eta and zeta
%                s : Handedness of the grid, 1 or -1
%          a, b, c : One-dimensional operators along xi, eta and zeta (see
%                    curvOperators1D)
%               xc : {x, y, z} of the centers, as columns
%       au, av, aw : Area vectors of the u-, v- and w-faces, {x, y, z}
%                    components as columns: a_xi = r_eta x r_zeta,
%                    a_eta = r_zeta x r_xi and a_zeta = r_xi x r_eta, from
%                    the nodes
%       Fu, Fv, Fw : Operators that take a scalar field at the centers and
%                    return a_xi . grad f at the u-faces, a_eta . grad f at
%                    the v-faces and a_zeta . grad f at the w-faces
%       De, Dn, Dc : Mimetic divergence along xi, eta and zeta, from the
%                    faces staggered along that axis to the centers
%                J : Volume of the cells, at the centers
%            cells : Logical mask of the cell centers among the centers
%
% The gradient at a face is that of grad3DCurv, all three components of it
% (see curvChainRule). The area vectors are written as curls of quantities
% that live on the edges,
%
%      a_xi = d(r_i * dr_j/dzeta)/deta - d(r_i * dr_j/deta)/dzeta, ...
%
% for (i, j) = (y, z), (z, x), (x, y), which makes the discrete surface of
% every cell closed: De*au + Dn*av + Dc*aw vanishes.

    if nargin < 5
        fluxes = true;
    end

    assert(ndims(X) == 3 && isequal(size(X), size(Y), size(Z)), ...
                         'X, Y and Z must be 3-D arrays of the same size');

    % Number of nodes along eta, xi and zeta
    [n, m, o] = size(X);

    % The grid is first moved to its centroid (see grad3DCurv)
    X = X-mean(X(:));
    Y = Y-mean(Y(:));
    Z = Z-mean(Z(:));
    [Xc, Yc, Zc, Xu, Yu, Zu, Xv, Yv, Zv, Xw, Yw, Zw] = grid3DCurv(k, X, Y, Z);

    % Coordinates of the nodes, of the centers and of the faces
    x = {mole_column(X), mole_column(Y), mole_column(Z)};
    xc = {mole_column(Xc), mole_column(Yc), mole_column(Zc)};
    xu = {mole_column(Xu), mole_column(Yu), mole_column(Zu)};
    xv = {mole_column(Xv), mole_column(Yv), mole_column(Zv)};
    xw = {mole_column(Xw), mole_column(Yw), mole_column(Zw)};

    % One-dimensional operators along xi, eta and zeta
    a = curvOperators1D(k, m-1);
    b = curvOperators1D(k, n-1);
    c = curvOperators1D(k, o-1);

    % From the nodes of a line to its cell centers: derivative and
    % interpolation, the latter as in grid3DCurv
    da = a.S*a.D;
    db = b.S*b.D;
    dc = c.S*c.D;
    pa = a.S*interpolFacesToCentersG1D(k+2, m-1);
    pb = b.S*interpolFacesToCentersG1D(k+2, n-1);
    pc = c.S*interpolFacesToCentersG1D(k+2, o-1);

    % Identities on the nodes and on the cell centers of each axis
    na = speye(m);
    nb = speye(n);
    nc = speye(o);
    ca = speye(m-1);
    cb = speye(n-1);
    cc = speye(o-1);

    % Area vectors of the faces, one Cartesian component at a time
    au = cell(1, 3);
    av = cell(1, 3);
    aw = cell(1, 3);
    for i = 1 : 3
        ri = x{mod(i, 3)+1};
        rj = x{mod(i+1, 3)+1};

        % r_i times the derivative of r_j along the edge, on the edges
        % that run along xi, eta and zeta
        Ee = (kron(nc, kron(nb, pa))*ri).*curvMetric(kron(nc, kron(nb, da)), rj);
        En = (kron(nc, kron(pb, na))*ri).*curvMetric(kron(nc, kron(db, na)), rj);
        Ec = (kron(pc, kron(nb, na))*ri).*curvMetric(kron(dc, kron(nb, na)), rj);

        au{i} = curvMetric(kron(cc, kron(db, na)), Ec) ...
               -curvMetric(kron(dc, kron(cb, na)), En);
        av{i} = curvMetric(kron(dc, kron(nb, ca)), Ee) ...
               -curvMetric(kron(cc, kron(nb, da)), Ec);
        aw{i} = curvMetric(kron(nc, kron(cb, da)), En) ...
               -curvMetric(kron(nc, kron(db, ca)), Ee);
    end

    if fluxes
        % d/dxi, d/deta and d/dzeta of the field at the u-, v- and w-faces
        Ue = kron(c.S, kron(b.S, a.G));
        Un = kron(c.S, kron(b.Tg, a.Ig)+kron(b.Tb, a.Ib));
        Uc = kron(c.Tg, kron(b.S, a.Ig))+kron(c.Tb, kron(b.S, a.Ib));

        Ve = kron(c.S, kron(b.Ig, a.Tg)+kron(b.Ib, a.Tb));
        Vn = kron(c.S, kron(b.G, a.S));
        Vc = kron(c.Tg, kron(b.Ig, a.S))+kron(c.Tb, kron(b.Ib, a.S));

        We = kron(c.Ig, kron(b.S, a.Tg))+kron(c.Ib, kron(b.S, a.Tb));
        Wn = kron(c.Ig, kron(b.Tg, a.S))+kron(c.Ib, kron(b.Tb, a.S));
        Wc = kron(c.G, kron(b.S, a.S));

        % Flux of the gradient across the faces
        f.Fu = curvChainRule({Ue, Un, Uc}, xc, au);
        f.Fv = curvChainRule({Ve, Vn, Vc}, xc, av);
        f.Fw = curvChainRule({We, Wn, Wc}, xc, aw);
    end

    % Mimetic divergence along xi, eta and zeta
    f.De = kron(c.S', kron(b.S', a.D));
    f.Dn = kron(c.S', kron(b.D, a.S'));
    f.Dc = kron(c.D, kron(b.S', a.S'));

    % Rows of the cell centers
    cells = false(m+1, n+1, o+1);
    cells(2:end-1, 2:end-1, 2:end-1) = true;
    f.cells = cells(:);

    % Volume of the cells, from the divergence of the position vector
    f.J = (f.De*(au{1}.*xu{1}+au{2}.*xu{2}+au{3}.*xu{3}) ...
          +f.Dn*(av{1}.*xv{1}+av{2}.*xv{2}+av{3}.*xv{3}) ...
          +f.Dc*(aw{1}.*xw{1}+aw{2}.*xw{2}+aw{3}.*xw{3}))/3;
    assert(all(isfinite(f.J(f.cells))) && all(f.J(f.cells) ~= 0), ...
           'The grid is degenerate: its Jacobian vanishes at some points.');

    f.m = m;
    f.n = n;
    f.o = o;
    f.s = sign(sum(f.J(f.cells)));
    f.a = a;
    f.b = b;
    f.c = c;
    f.xc = xc;
    f.au = au;
    f.av = av;
    f.aw = aw;
end

function x = mole_column(X)
% Flattens a field laid out like meshgrid, with xi running fastest
    x = reshape(permute(X, [2 1 3]), [], 1);
end
