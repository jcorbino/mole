function G = grad3DCurv(k, X, Y, Z)
% Returns a three-dimensional curvilinear mimetic gradient operator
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
% For an n by m by o nodal grid, G takes a scalar field given at the
% (m+1)(n+1)(o+1) centers and returns [Gx; Gy; Gz], its x-, y- and
% z-derivative at the m(n-1)(o-1) u-faces, the (m-1)n(o-1) v-faces and the
% (m-1)(n-1)o w-faces. grid3DCurv gives the coordinates of all those
% points; the field should be sampled there.
%
% Each component comes from the chain rule, e.g.
%
%      df/dx = (A*df/dxi + B*df/deta + C*df/dzeta)/J
%
% where A, B and C are the cofactors of the first row of the Jacobian
% matrix and J is its determinant, and all of it is of order k: the
% derivative along the axis a face is staggered on is the mimetic gradient,
% the derivatives along the other two are of order k as well, and the
% metrics are those same three operators applied to the coordinates of the
% centers (see curvChainRule). On a Cartesian grid G reduces to grad3D, and
% on a tensor-product one to grad3DNonUniform.
%
% Like grad3D, G never reads the values of the field on the edges or at the
% corners of the grid.

    assert(ndims(X) == 3 && isequal(size(X), size(Y), size(Z)), ...
                         'X, Y and Z must be 3-D arrays of the same size');

    % Number of nodes along eta, xi and zeta
    [n, m, o] = size(X);

    % Where the scalar field lives. The grid is first moved to its
    % centroid: the metrics are differences of these coordinates, and this
    % keeps their roundoff relative to the size of the grid rather than to
    % how far from the origin it happens to be.
    [Xc, Yc, Zc] = grid3DCurv(k, X-mean(X(:)), Y-mean(Y(:)), Z-mean(Z(:)));
    x = {mole_column(Xc), mole_column(Yc), mole_column(Zc)};

    % One-dimensional operators along xi, eta and zeta
    a = curvOperators1D(k, m-1);
    b = curvOperators1D(k, n-1);
    c = curvOperators1D(k, o-1);

    % d/dxi, d/deta and d/dzeta at the u-faces
    Ue = kron(c.S, kron(b.S, a.G));
    Un = kron(c.S, kron(b.Tg, a.Ig)+kron(b.Tb, a.Ib));
    Uc = kron(c.Tg, kron(b.S, a.Ig))+kron(c.Tb, kron(b.S, a.Ib));
    % Apply transformation
    Gx = curvChainRule({Ue, Un, Uc}, x, 1);

    % d/dxi, d/deta and d/dzeta at the v-faces
    Ve = kron(c.S, kron(b.Ig, a.Tg)+kron(b.Ib, a.Tb));
    Vn = kron(c.S, kron(b.G, a.S));
    Vc = kron(c.Tg, kron(b.Ig, a.S))+kron(c.Tb, kron(b.Ib, a.S));
    Gy = curvChainRule({Ve, Vn, Vc}, x, 2);

    % d/dxi, d/deta and d/dzeta at the w-faces
    We = kron(c.Ig, kron(b.S, a.Tg))+kron(c.Ib, kron(b.S, a.Tb));
    Wn = kron(c.Ig, kron(b.Tg, a.S))+kron(c.Ib, kron(b.Tb, a.S));
    Wc = kron(c.G, kron(b.S, a.S));
    Gz = curvChainRule({We, Wn, Wc}, x, 3);

    % Final 3D curvilinear mimetic gradient operator (d/dx, d/dy, d/dz)
    G = [Gx; Gy; Gz];
end

function x = mole_column(X)
% Flattens a meshgrid-like array with xi running fastest
    x = reshape(permute(X, [2 1 3]), [], 1);
end
