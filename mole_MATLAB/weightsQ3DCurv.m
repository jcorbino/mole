function Q = weightsQ3DCurv(k, X, Y, Z)
% Returns the weights of the mimetic quadrature Q on a three-dimensional
% curvilinear grid: Q'*f is the integral of a scalar field f given at the
% centers
%
% Parameters:
%                k : Order of accuracy
%                X : x-coordinates (physical) of meshgrid
%                Y : y-coordinates (physical) of meshgrid
%                Z : z-coordinates (physical) of meshgrid
%
% For an n by m by o nodal grid, f is given at the (m+1)(n+1)(o+1)
% centers, laid out as lap3DCurv takes it. grid3DCurv gives the
% coordinates of those points; the field should be sampled there. The grid
% needs at least 2k+2 nodes along each axis.
%
% The weights are those of weightsQ at unit step along each logical axis,
% times the volume of the cell. That volume is the one lap3DCurv divides
% by (see curvFlux3D), so the sum of lap3DCurv(k, X, Y, Z)*f with these
% weights is the flux of the gradient through the boundary, to roundoff:
% the discrete Gauss theorem. With div3DCurv it holds to order k only. The
% quadrature is of order k, and the boundary points have no weight.
%
% The weights add up to the volume of the grid, whichever its handedness.
% On a rough grid the volume of a cell may come out negative when k is
% high. The weight of that cell is then negative too: made positive, the
% Gauss theorem would not hold.
%
% On a Cartesian grid Q is weightsQ3D, and weightsQ3DNonUniform on a
% tensor-product one.

    f = curvFlux3D(k, X, Y, Z, false);

    Qm = weightsQ(k, f.m-1, 1);
    Qn = weightsQ(k, f.n-1, 1);
    Qo = weightsQ(k, f.o-1, 1);

    % The volumes are negative on a left-handed grid. The sign is that of
    % the whole grid, whose volume the weights add up to, and not of each
    % cell, so that the weight of a cell and the volume that lap3DCurv
    % divides by go together
    Q = kron(Qo, kron(Qn, Qm)).*f.J;
    if sum(Q) < 0
        Q(f.cells) = -Q(f.cells);
    end
end
