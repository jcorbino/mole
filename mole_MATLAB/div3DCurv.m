function D = div3DCurv(k, X, Y, Z)
% Returns a three-dimensional curvilinear mimetic divergence operator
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
% For an n by m by o nodal grid, D takes [U; V; W] and returns their
% divergence at the (m+1)(n+1)(o+1) centers, with U, V and W the x-, y- and
% z-component of the vector field at the m(n-1)(o-1) u-faces, the
% (m-1)n(o-1) v-faces and the (m-1)(n-1)o w-faces. grid3DCurv gives the
% coordinates of all those points; the fields should be sampled there. As
% with div3D, the rows of the boundary points are left empty.
%
% Each component is differentiated with the chain rule, e.g.
%
%      dU/dx = (A*dU/dxi + B*dU/deta + C*dU/dzeta)/J
%
% where A, B and C are the cofactors of the first row of the Jacobian
% matrix and J is its determinant, and all of it is of order k: the
% derivative along the axis a face is staggered on is the mimetic
% divergence, the derivatives along the other two are of order k as well,
% and the metrics are those same three operators applied to the coordinates
% of the faces (see curvChainRule). On a Cartesian grid D reduces to div3D,
% and on a tensor-product one to div3DNonUniform.

    assert(ndims(X) == 3 && isequal(size(X), size(Y), size(Z)), ...
                         'X, Y and Z must be 3-D arrays of the same size');

    % Number of nodes along eta, xi and zeta
    [n, m, o] = size(X);

    % Where U, V and W live. The grid is first moved to its centroid: the
    % metrics are differences of these coordinates, and this keeps their
    % roundoff relative to the size of the grid rather than to how far from
    % the origin it happens to be.
    [~, ~, ~, Xu, Yu, Zu, Xv, Yv, Zv, Xw, Yw, Zw] = ...
               grid3DCurv(k, X-mean(X(:)), Y-mean(Y(:)), Z-mean(Z(:)));
    u = {mole_column(Xu), mole_column(Yu), mole_column(Zu)};
    v = {mole_column(Xv), mole_column(Yv), mole_column(Zv)};
    w = {mole_column(Xw), mole_column(Yw), mole_column(Zw)};

    % One-dimensional operators along xi, eta and zeta
    a = curvOperators1D(k, m-1);
    b = curvOperators1D(k, n-1);
    c = curvOperators1D(k, o-1);

    % Rows of the cell centers
    cells = false(m+1, n+1, o+1);
    cells(2:end-1, 2:end-1, 2:end-1) = true;
    cells = cells(:);

    % d/dxi, d/deta and d/dzeta of U
    Ue = kron(c.S', kron(b.S', a.D));
    Un = kron(c.S', kron(b.Td, a.Id));
    Uc = kron(c.Td, kron(b.S', a.Id));
    % Apply transformation
    Dx = curvChainRule({Ue, Un, Uc}, u, 1, cells);

    % d/dxi, d/deta and d/dzeta of V
    Ve = kron(c.S', kron(b.Id, a.Td));
    Vn = kron(c.S', kron(b.D, a.S'));
    Vc = kron(c.Td, kron(b.Id, a.S'));
    Dy = curvChainRule({Ve, Vn, Vc}, v, 2, cells);

    % d/dxi, d/deta and d/dzeta of W
    We = kron(c.Id, kron(b.S', a.Td));
    Wn = kron(c.Id, kron(b.Td, a.S'));
    Wc = kron(c.D, kron(b.S', a.S'));
    Dz = curvChainRule({We, Wn, Wc}, w, 3, cells);

    % Final 3D curvilinear mimetic divergence operator (d/dx + d/dy + d/dz)
    D = [Dx Dy Dz];
end

function x = mole_column(X)
% Flattens a meshgrid-like array with xi running fastest
    x = reshape(permute(X, [2 1 3]), [], 1);
end
