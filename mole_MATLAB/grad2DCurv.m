function G = grad2DCurv(k, X, Y)
% Returns a two-dimensional curvilinear mimetic gradient operator
%
% Parameters:
%                k : Order of accuracy
%                X : x-coordinates (physical) of meshgrid
%                Y : y-coordinates (physical) of meshgrid
%
% The grid needs at least 2k+2 nodes along each axis, that is 2k+1 cells,
% the least that div takes.
%
% For an n by m nodal grid, G takes a scalar field given at the (m+1)(n+1)
% centers and returns [Gx; Gy], with Gx its x-derivative at the m(n-1)
% u-faces and Gy its y-derivative at the (m-1)n v-faces. grid2DCurv gives
% the coordinates of all those points; the field should be sampled there.
%
% Each component comes from the chain rule,
%
%      df/dx = ( y_eta*df/dxi - y_xi*df/deta)/J
%      df/dy = (-x_eta*df/dxi + x_xi*df/deta)/J,    J = x_xi*y_eta - x_eta*y_xi
%
% and all of it is of order k: the derivative along the axis a face is
% staggered on is the mimetic gradient, the derivative along the other one
% is of order k as well, and the metrics are those same two operators
% applied to the coordinates of the centers (see curvChainRule). On a
% Cartesian grid G reduces to grad2D, and on a tensor-product one to
% grad2DNonUniform.
%
% Like grad2D, G never reads the four corner values of the field.

    assert(ismatrix(X) && isequal(size(X), size(Y)), ...
                                   'X and Y must be matrices of the same size');

    % Number of nodes along eta and along xi
    [n, m] = size(X);

    % Where the scalar field lives. The grid is first moved to its
    % centroid: the metrics are differences of these coordinates, and this
    % keeps their roundoff relative to the size of the grid rather than to
    % how far from the origin it happens to be.
    [Xc, Yc] = grid2DCurv(k, X-mean(X(:)), Y-mean(Y(:)));
    xc = reshape(Xc', [], 1);
    yc = reshape(Yc', [], 1);

    % One-dimensional operators along xi and along eta
    a = curvOperators1D(k, m-1);
    b = curvOperators1D(k, n-1);

    % d/dxi and d/deta at the u-faces
    Ue = kron(b.S, a.G);
    Un = kron(b.Tg, a.Ig)+kron(b.Tb, a.Ib);
    % d/dxi and d/deta at the v-faces
    Ve = kron(b.Ig, a.Tg)+kron(b.Ib, a.Tb);
    Vn = kron(b.G, a.S);

    % Apply transformation
    Gx = curvChainRule({Ue, Un}, {xc, yc}, 1);
    Gy = curvChainRule({Ve, Vn}, {xc, yc}, 2);

    % Final 2D curvilinear mimetic gradient operator (d/dx, d/dy)
    G = [Gx; Gy];
end
