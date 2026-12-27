function Q = weightsQNonUniform(k, ticks)
% Returns the m+2 weights of the mimetic quadrature Q on a one-dimensional
% non-uniform grid: Q'*f is the integral of a scalar field f given at the
% centers
%
% Parameters:
%                k : Order of accuracy
%                ticks : Edges' ticks e.g. [0 0.1 0.15 0.2 0.3 0.4 0.45]
%
% The weights are those of weightsQ at unit step, times the size of each
% cell as divNonUniform measures it. So the sum of that divergence
% telescopes: for any field v given at the edges,
%
%      Q'*(divNonUniform(k, ticks)*v) = v(end)-v(1)
%
% to roundoff, for increasing ticks. The two boundary points have no
% weight.
%
% As with divNonUniform, the order k is reached when the edges are the
% images of a uniform grid under a smooth stretching, and f is given at
% the images of the cell centers of that grid,
%
%      centers = interpolFacesToCentersG1D(k, m)*ticks(:);
%
% for m cells. Those are not the midpoints of the edges: with f taken at
% the midpoints, the quadrature is of order 2 for every k.

    m = numel(ticks)-1;

    % Size of the cells, using the uniform operator and the ticks
    J = div(k, m, 1)*ticks(:);

    Q = weightsQ(k, m, 1).*abs(J);
end
