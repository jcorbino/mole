function R = interpolFineToCoarse1D(k, m, r)
% Returns a m by r*m one-dimensional conservative interpolator from the
% cell centers of a grid of r*m cells to those of the grid that merges
% every r of them into one
%
% Parameters:
%                k : Order of accuracy
%                m : Number of cells of the coarse grid
%                r : Number of fine cells per coarse cell
%
% The cell centers are those of interpolCoarseToFine1D, which goes the
% opposite way. For r = 1, R is the identity.
%
% R keeps the integral of the field. With Qc and Qf the weights of the
% cells of the two grids (weightsQ without its two boundary entries),
%
%      Qc'*R = Qf'
%
% to roundoff: what R*f adds up to on the coarse grid is what f adds up to
% on the fine one. Applied to the flux through the side that a refined grid
% shares with a coarse one, this is what makes the two exchange exactly
% the same amount. R is exact for polynomials of degree k-1.
%
% R*f is the mimetic divergence, on the coarse grid, of the running
% integral of f: the field at the fine nodes whose mimetic divergence is f.
% At k = 2 that is the average of the r fine values of each coarse cell.
% For k >= 4 it is not, and it cannot be replaced by it: the average is of
% order 2 and loses the integral, and the transpose of
% interpolCoarseToFine1D scaled by the weights keeps the integral but does
% not reproduce a constant. For k >= 4, R is a full matrix whose entries
% decay away from the diagonal.

    % Assertions (those of div, plus the ratio):
    assert(k >= 2, 'k >= 2');
    assert(k <= 8, 'k <= 8');
    assert(mod(k, 2) == 0, 'k % 2 = 0');
    assert(m >= 2*k+1, ['m >= ' num2str(2*k+1) ' for k = ' num2str(k)]);
    assert(r >= 1 && r == round(r), 'r must be a positive integer');

    C = div(k, m, 1);
    F = div(k, r*m, 1/r);

    % Running integral at the coarse nodes, zero at the first one. For any
    % f, X*f is F(2:end-1, 2:end)\f at every r-th node: only those rows of
    % the inverse are needed, and they come from the transposed system
    A = F(2 : end-1, 2 : end);
    E = full(sparse(r : r : r*m, 1 : m, 1, r*m, m));
    X = [zeros(1, r*m); (A'\E)'];

    R = sparse(C(2 : end-1, :)*X);
end
