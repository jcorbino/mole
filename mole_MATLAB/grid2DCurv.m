function [Xc, Yc, Xu, Yu, Xv, Yv] = grid2DCurv(k, X, Y)
% Returns the staggered grid of the two-dimensional curvilinear mimetic
% operators, that is, the physical coordinates of the points where
% div2DCurv, grad2DCurv and lap2DCurv take and return their fields
%
% Returns (laid out like X and Y: rows along eta, columns along xi):
%           Xc, Yc : Centers, (n+1) by (m+1): the cell centers, plus the
%                    midpoints of the boundary edges, plus the four
%                    corners. Scalar fields live here
%           Xu, Yu : u-faces, (n-1) by m: the midpoints of the edges that
%                    join two nodes along eta. The x-component of a vector
%                    field lives here
%           Xv, Yv : v-faces, n by (m-1): the midpoints of the edges that
%                    join two nodes along xi. The y-component of a vector
%                    field lives here
%
% Parameters:
%                k : Order of accuracy of the operators
%                X : x-coordinates (physical) of meshgrid, n by m
%                Y : y-coordinates (physical) of meshgrid, n by m
%
% The grid needs at least 2k+2 nodes along each axis, that is 2k+1 cells,
% the least that div takes.
%
% A field is handed to an operator flattened with xi running fastest, e.g.
% reshape(U', [], 1) for U = f(Xu, Yu); reshape(C, m+1, n+1)' turns a
% flattened scalar back into the layout of Xc.
%
% "Midpoint" is meant in the logical space. In the physical one the points
% are found by interpolating the nodes with order k+2, two orders above the
% operators: div2DCurv and grad2DCurv compute their metrics from these very
% points, so sampling the fields here is what makes them exact for linear
% fields on any grid. On a smooth grid the points lie within O(h^(k+2)) of
% the mapped midpoints, which is close enough for the operators to stay of
% order k when the fields are sampled on an analytic mapping instead.
% Averaging neighboring nodes instead is neither: it limits the operators
% to second order, and the gradient to first order at the boundary faces.

    assert(k >= 2 && k <= 8 && mod(k, 2) == 0, 'k must be 2, 4, 6 or 8');
    assert(ismatrix(X) && isequal(size(X), size(Y)), ...
                                   'X and Y must be matrices of the same size');

    [n, m] = size(X);
    assert(min(m, n)-1 >= 2*k+1, ['At least ' num2str(2*k+1) ' cells (' ...
        num2str(2*k+2) ' nodes) along each axis for k = ' num2str(k)]);

    % Nodes to centers along xi (columns) and along eta (rows)
    Pm = interpolFacesToCentersG1D(k+2, m-1);
    Pn = interpolFacesToCentersG1D(k+2, n-1);

    Xc = Pn*X*Pm';
    Yc = Pn*Y*Pm';

    if nargout > 2
        % The faces are nodes along one axis and cell centers along the other
        Pm = Pm(2:end-1, :);
        Pn = Pn(2:end-1, :);

        Xu = Pn*X;
        Yu = Pn*Y;
        Xv = X*Pm';
        Yv = Y*Pm';
    end
end
