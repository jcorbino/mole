function [Xc, Yc, Zc, Xu, Yu, Zu, Xv, Yv, Zv, Xw, Yw, Zw] = grid3DCurv(k, X, Y, Z)
% Returns the staggered grid of the three-dimensional curvilinear mimetic
% operators, that is, the physical coordinates of the points where
% div3DCurv, grad3DCurv and lap3DCurv take and return their fields
%
% Returns (laid out like X, Y and Z: eta, xi and zeta along the first,
% second and third dimension):
%       Xc, Yc, Zc : Centers, (n+1) by (m+1) by (o+1): the cell centers
%                    plus the points on the boundary. Scalar fields live
%                    here
%       Xu, Yu, Zu : u-faces, (n-1) by m by (o-1): the centers of the faces
%                    xi = const. The x-component of a vector field lives
%                    here
%       Xv, Yv, Zv : v-faces, n by (m-1) by (o-1): the centers of the faces
%                    eta = const. The y-component lives here
%       Xw, Yw, Zw : w-faces, (n-1) by (m-1) by o: the centers of the faces
%                    zeta = const. The z-component lives here
%
% Parameters:
%                k : Order of accuracy of the operators
%                X : x-coordinates (physical) of meshgrid, n by m by o
%                Y : y-coordinates (physical) of meshgrid, n by m by o
%                Z : z-coordinates (physical) of meshgrid, n by m by o
%
% The grid needs at least 2k+2 nodes along each axis, that is 2k+1 cells,
% the least that div takes.
%
% A field is handed to an operator flattened with xi running fastest, e.g.
% reshape(permute(U, [2 1 3]), [], 1) for U = f(Xu, Yu, Zu);
% permute(reshape(C, m+1, n+1, o+1), [2 1 3]) turns a flattened scalar back
% into the layout of Xc.
%
% See grid2DCurv for how the points are found and why the fields should be
% sampled on them.

    assert(k >= 2 && k <= 8 && mod(k, 2) == 0, 'k must be 2, 4, 6 or 8');
    assert(ndims(X) == 3 && isequal(size(X), size(Y), size(Z)), ...
                         'X, Y and Z must be 3-D arrays of the same size');

    [n, m, o] = size(X);
    assert(min([m n o])-1 >= 2*k+1, ['At least ' num2str(2*k+1) ' cells (' ...
        num2str(2*k+2) ' nodes) along each axis for k = ' num2str(k)]);

    % Nodes to centers along xi, eta and zeta
    Pm = interpolFacesToCentersG1D(k+2, m-1);
    Pn = interpolFacesToCentersG1D(k+2, n-1);
    Po = interpolFacesToCentersG1D(k+2, o-1);

    Xc = mole_along(mole_along(mole_along(X, Pn, 1), Pm, 2), Po, 3);
    Yc = mole_along(mole_along(mole_along(Y, Pn, 1), Pm, 2), Po, 3);
    Zc = mole_along(mole_along(mole_along(Z, Pn, 1), Pm, 2), Po, 3);

    if nargout > 3
        % The faces are nodes along one axis and cell centers along the
        % other two
        Pm = Pm(2:end-1, :);
        Pn = Pn(2:end-1, :);
        Po = Po(2:end-1, :);

        Xu = mole_along(mole_along(X, Pn, 1), Po, 3);
        Yu = mole_along(mole_along(Y, Pn, 1), Po, 3);
        Zu = mole_along(mole_along(Z, Pn, 1), Po, 3);

        Xv = mole_along(mole_along(X, Pm, 2), Po, 3);
        Yv = mole_along(mole_along(Y, Pm, 2), Po, 3);
        Zv = mole_along(mole_along(Z, Pm, 2), Po, 3);

        Xw = mole_along(mole_along(X, Pn, 1), Pm, 2);
        Yw = mole_along(mole_along(Y, Pn, 1), Pm, 2);
        Zw = mole_along(mole_along(Z, Pn, 1), Pm, 2);
    end
end

function B = mole_along(A, P, dim)
% Applies the matrix P to every line of the 3-D array A that runs along
% its dimension dim
    sz = [size(A, 1) size(A, 2) size(A, 3)];
    order = [dim setdiff(1:3, dim)];

    B = reshape(permute(A, order), sz(dim), []);
    B = reshape(full(P*B), [size(P, 1) sz(order(2:3))]);
    B = ipermute(B, order);
end
