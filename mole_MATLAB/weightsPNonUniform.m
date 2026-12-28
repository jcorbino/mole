function P = weightsPNonUniform(k, ticks)
% Returns the m+1 weights of the mimetic quadrature P on a one-dimensional
% non-uniform grid: P'*u is the integral of a field u given at the edges,
% and P'*(u.*v) that of the product of two
%
% Parameters:
%                k : Order of accuracy
%                ticks : Cell centers' ticks e.g. [0 0.5 1 3 5 7 8 9 9.5 10]
%                        (including the boundaries!)
%
% The weights are those of weightsP at unit step, times the spacing of the
% centers as gradNonUniform measures it. So the sum of that gradient
% telescopes: for any field f given at the centers,
%
%      P'*(gradNonUniform(k, ticks)*f) = f(end)-f(1)
%
% to roundoff, for increasing ticks.
%
% The ticks may also decrease: the weights are the same, and they add up
% to the length of the grid. On rough ticks gradNonUniform may measure a
% negative spacing between two centers when k is high. The weight of that
% edge is then negative too: made positive, the sum above would not
% telescope.
%
% As with gradNonUniform, the order k is reached when the ticks are the
% images of a uniform staggered grid under a smooth stretching. The cell
% centers are then not the midpoints of the edges: with the midpoints, the
% quadrature is of order 2 for every k. For m cells,
%
%      ticks = interpolFacesToCentersG1D(k, m)*edges(:);
%
% gives the cell centers to order k from the edges, boundaries included.

    m = numel(ticks)-2;

    % Spacing of the centers, using the uniform operator and the ticks.
    % Decreasing ticks are taken with the opposite sign: the sign is that of
    % the whole grid and not of each edge, so that the weight of an edge and
    % the spacing that gradNonUniform divides by go together
    J = grad(k, m, 1)*(sign(ticks(end)-ticks(1))*ticks(:));

    P = weightsP(k, m, 1).*J;
end
