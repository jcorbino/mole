function P = interpolCoarseToFine1D(k, m, r)
% Returns a r*m by m one-dimensional interpolator from the cell centers of
% a grid of m cells to those of the grid that splits every cell into r
%
% Parameters:
%                k : Order of accuracy
%                m : Number of cells of the coarse grid
%                r : Number of fine cells per coarse cell
%
% In units of the coarse step, the coarse cell centers are 1 : m and the
% fine ones ((1 : r*m)-0.5)/r+0.5. Neither set includes the two boundary
% points. For r = 1, P is the identity.
%
% Every fine value comes from the k+2 nearest coarse ones, so P is exact
% for polynomials of degree k+1: two orders above the operators, on
% purpose. With k points the result is of order k as well, but its error is
% several times that of the operators, and a refined grid that takes its
% boundary values from a coarse one inherits it: a smooth solution then
% comes out less accurate with the refinement than without it.
%
% Together with interpolFineToCoarse1D, P couples a refined grid to a
% coarse one (see examples_C++/amr_elliptic2D_conservative.cpp).

    % Assertions (those of div, plus the ratio):
    assert(k >= 2, 'k >= 2');
    assert(k <= 8, 'k <= 8');
    assert(mod(k, 2) == 0, 'k % 2 = 0');
    assert(m >= 2*k+1, ['m >= ' num2str(2*k+1) ' for k = ' num2str(k)]);
    assert(r >= 1 && r == round(r), 'r must be a positive integer');

    % Given as an integer type (int32(4), say), k, m or r would turn the
    % arithmetic below into that of integers
    k = double(k); m = double(m); r = double(r);

    q = k+2; % Points per fine value

    rows = repmat((1 : r*m)', 1, q);
    cols = zeros(r*m, q);
    vals = zeros(r*m, q);

    for i = 1 : r*m
        x = (i-0.5)/r+0.5;
        % The q coarse centers around x, shifted inward at the two ends
        s = min(max(ceil(x-q/2), 1), m-q+1)+(0 : q-1);
        % Lagrange weights
        for j = 1 : q
            o = s([1 : j-1, j+1 : q]);
            vals(i, j) = prod((x-o)./(s(j)-o));
        end
        cols(i, :) = s;
    end

    P = sparse(rows, cols, vals, r*m, m);
end
