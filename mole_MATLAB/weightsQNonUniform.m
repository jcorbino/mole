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
% The ticks may also decrease: the weights are the same, and they add up
% to the length of the grid. On rough ticks divNonUniform may measure a
% negative size for a cell when k is high. The weight of that cell is then
% negative too: made positive, the sum above would not telescope.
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

    % Size of the cells, using the uniform operator and the ticks. Decreasing
    % ticks are taken with the opposite sign: the sign is that of the whole
    % grid and not of each cell, so that the weight of a cell and the size
    % that divNonUniform divides by go together
    J = div(k, m, 1)*(sign(ticks(end)-ticks(1))*ticks(:));

    Q = weightsQ(k, m, 1).*J;
end
