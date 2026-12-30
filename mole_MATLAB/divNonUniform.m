function D = divNonUniform(k, ticks)
% Returns a m+2 by m+1 one-dimensional non-uniform mimetic divergence
% operator
%
% Parameters:
%                k : Order of accuracy
%                ticks : Edges' ticks e.g. [0 0.1 0.15 0.2 0.3 0.4 0.45]
%
% The order k is reached when the edges are the images x(xi) of a uniform
% grid under a smooth stretching x. The divergence is then returned at the
% images of the cell centers of that uniform grid, which are not the
% midpoints of the edges: taken at the midpoints, it is of order 2 for
% every k. For m cells,
%
%      centers = interpolFacesToCentersG1D(k, m)*ticks(:);
%
% gives those cell centers to order k, boundaries included, as
% gradNonUniform takes them. The slope of the stretching must not be zero
% at a wall, as it is with cosine clustering: see gradNonUniform.
%
% The Laplacian divNonUniform(k, ticks)*gradNonUniform(k, centers) takes
% its boundary conditions from robinBCNonUniform or mixedBCNonUniform,
% which take the cell centers too.

    % Get uniform operator without scaling
    D = div(k, length(ticks)-1, 1);
    
    [m, ~] = size(D);
    
    % Compute the Jacobian using the uniform operator and the ticks
    if size(ticks, 1) == 1
        J = spdiags((D*ticks').^-1, 0, m, m);
    else
        J = spdiags((D*ticks).^-1, 0, m, m);
    end
    
    % This is the non-uniform operator
    D = J*D;
end
