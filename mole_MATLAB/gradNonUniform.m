function G = gradNonUniform(k, ticks)
% Returns a m+1 by m+2 one-dimensional non-uniform mimetic gradient
% operator
%
% Parameters:
%                k : Order of accuracy
%                ticks : Cell centers' ticks e.g. [0 0.5 1 3 5 7 8 9 9.5 10]
%                        (including the boundaries!)
%
% The order k is reached when the ticks are the images x(xi) of a uniform
% staggered grid under a smooth stretching x. The cell centers are then not
% the midpoints of the edges: built on the midpoints, the operator is of
% order 2 for every k. For m cells,
%
%      ticks = interpolFacesToCentersG1D(k, m)*edges(:);
%
% gives the cell centers to order k from the edges, boundaries included.
%
% The slope of the stretching must not be zero at a wall. With cosine
% clustering, edges = (1-cos(pi*s))/2 for s from 0 to 1, it is: at k = 4
% and 8 the size measured at the wall is then negative, and with a
% Dirichlet condition there a time-dependent solution blows up. Mix in
% 10 % of the uniform grid,
%
%      edges = 0.9*(1-cos(pi*s))/2 + 0.1*s;
%
% To check any grid with increasing ticks: grad(k, m, 1)*ticks(:) and the
% inner entries of div(k, m, 1)*edges(:) must all be positive, and the
% first and the last of the former not far smaller than their neighbors.
%
% The boundary operators that go with this gradient, robinBCNonUniform and
% mixedBCNonUniform, take the same ticks.

    % Get uniform operator without scaling
    G = grad(k, length(ticks)-2, 1);
    
    [m, ~] = size(G);
    
    % Compute the Jacobian using the uniform operator and the ticks
    if size(ticks, 1) == 1
        J = spdiags((G*ticks').^-1, 0, m, m);
    else
        J = spdiags((G*ticks).^-1, 0, m, m);
    end
    
    % This is the non-uniform operator
    G = J*G;
end
