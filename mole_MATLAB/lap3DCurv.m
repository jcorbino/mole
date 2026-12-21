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
% the least that div takes.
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

    % Flux of the gradient across the faces
    Fu = curvChainRule({Ue, Un, Uc}, xc, au);
    Fv = curvChainRule({Ve, Vn, Vc}, xc, av);
    Fw = curvChainRule({We, Wn, Wc}, xc, aw);

    % Mimetic divergence along xi, eta and zeta
    De = kron(c.S', kron(b.S', a.D));
    Dn = kron(c.S', kron(b.D, a.S'));
    Dc = kron(c.D, kron(b.S', a.S'));

    % Rows of the cell centers
    cells = false(m+1, n+1, o+1);
    cells(2:end-1, 2:end-1, 2:end-1) = true;
    cells = cells(:);

    % Volume of the cells, from the divergence of the position vector
    J = (De*(au{1}.*xu{1}+au{2}.*xu{2}+au{3}.*xu{3}) ...
        +Dn*(av{1}.*xv{1}+av{2}.*xv{2}+av{3}.*xv{3}) ...
        +Dc*(aw{1}.*xw{1}+aw{2}.*xw{2}+aw{3}.*xw{3}))/3;
    assert(all(isfinite(J(cells))) && all(J(cells) ~= 0), ...
           'The grid is degenerate: its Jacobian vanishes at some points.');

    w = zeros(size(J));
    w(cells) = 1./J(cells);

    % Final 3D curvilinear mimetic Laplacian operator
    L = spdiags(w, 0, numel(w), numel(w))*(De*Fu+Dn*Fv+Dc*Fw);
end

function x = mole_column(X)
% Flattens a field laid out like meshgrid, with xi running fastest
    x = reshape(permute(X, [2 1 3]), [], 1);
end
