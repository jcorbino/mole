function Q = weightsQ2DCurv(k, X, Y)
% Returns the weights of the mimetic quadrature Q on a two-dimensional
% curvilinear grid: Q'*f is the integral of a scalar field f given at the
% centers
%
% Parameters:
%                k : Order of accuracy
%                X : x-coordinates (physical) of meshgrid
%                Y : y-coordinates (physical) of meshgrid
%
% For an n by m nodal grid, f is given at the (m+1)(n+1) centers, laid out
% as lap2DCurv takes it. grid2DCurv gives the coordinates of those points;
% the field should be sampled there. The grid needs at least 2k+2 nodes
% along each axis.
%
% The weights are those of weightsQ at unit step along each logical axis,
% times the area of the cell. That area is the one lap2DCurv divides by
% (see curvFlux2D), so the sum of lap2DCurv(k, X, Y)*f with these weights
% is the flux of the gradient through the boundary, to roundoff: the
% discrete Gauss theorem. With div2DCurv it holds to order k only. The
% quadrature is of order k, and the boundary points have no weight.
%
% The weights add up to the area of the grid, whichever its handedness. On
% a rough grid the area of a cell may come out negative when k is high.
% The weight of that cell is then negative too: made positive, the Gauss
% theorem would not hold.
%
% On a Cartesian grid Q is weightsQ2D, and weightsQ2DNonUniform on a
% tensor-product one.

    f = curvFlux2D(k, X, Y, false);

    Qm = weightsQ(k, f.m-1, 1);
    Qn = weightsQ(k, f.n-1, 1);

    % The areas are negative on a left-handed grid. The sign is that of the
    % whole grid, whose area the weights add up to, and not of each cell, so
    % that the weight of a cell and the area that lap2DCurv divides by go
    % together
    Q = kron(Qn, Qm).*f.J;
    if sum(Q) < 0
        Q(f.cells) = -Q(f.cells);
    end
end
