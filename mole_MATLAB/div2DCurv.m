function D = div2DCurv(k, X, Y)
% Returns a two-dimensional curvilinear mimetic divergence operator
%
% Parameters:
%                k : Order of accuracy
%                X : x-coordinates (physical) of meshgrid
%                Y : y-coordinates (physical) of meshgrid
%
% The grid needs at least 2k+2 nodes along each axis, that is 2k+1 cells,
% the least that div takes.
%
% For an n by m nodal grid, D takes [U; V] and returns their divergence at
% the (m+1)(n+1) centers, with U the x-component of the vector field at the
% m(n-1) u-faces and V its y-component at the (m-1)n v-faces. grid2DCurv
% gives the coordinates of all those points; the fields should be sampled
% there. As with div2D, the rows of the boundary points are left empty.
%
% Each component is differentiated with the chain rule,
%
%      dU/dx = ( y_eta*dU/dxi - y_xi*dU/deta)/J
%      dV/dy = (-x_eta*dV/dxi + x_xi*dV/deta)/J,    J = x_xi*y_eta - x_eta*y_xi
%
% and all of it is of order k: the derivative along the axis a face is
% staggered on is the mimetic divergence, the derivative along the other one
% is of order k as well, and the metrics are those same two operators
% applied to the coordinates of the faces (see curvChainRule). On a
% Cartesian grid D reduces to div2D, and on a tensor-product one to
% div2DNonUniform.

    assert(ismatrix(X) && isequal(size(X), size(Y)), ...
                                   'X and Y must be matrices of the same size');

    % Number of nodes along eta and along xi
    [n, m] = size(X);

    % Where U and V live. The grid is first moved to its centroid: the
    % metrics are differences of these coordinates, and this keeps their
    % roundoff relative to the size of the grid rather than to how far from
    % the origin it happens to be.
    [~, ~, Xu, Yu, Xv, Yv] = grid2DCurv(k, X-mean(X(:)), Y-mean(Y(:)));
    xu = reshape(Xu', [], 1);
    yu = reshape(Yu', [], 1);
    xv = reshape(Xv', [], 1);
    yv = reshape(Yv', [], 1);

    % One-dimensional operators along xi and along eta
    a = curvOperators1D(k, m-1);
    b = curvOperators1D(k, n-1);

    % Rows of the cell centers
    cells = false(m+1, n+1);
    cells(2:end-1, 2:end-1) = true;
    cells = cells(:);

    % d/dxi and d/deta of U
    Ue = kron(b.S', a.D);
    Un = kron(b.Td, a.Id);
    % d/dxi and d/deta of V
    Ve = kron(b.Id, a.Td);
    Vn = kron(b.D, a.S');

    % Apply transformation
    Dx = curvChainRule({Ue, Un}, {xu, yu}, 1, cells);
    Dy = curvChainRule({Ve, Vn}, {xv, yv}, 2, cells);

    % Final 2D curvilinear mimetic divergence operator (d/dx, d/dy)
    D = [Dx Dy];
end
