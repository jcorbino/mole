function N = nodal(k, m, dx, nu)
% Returns a m by m one-dimensional operator that approximates the
% nu-th order derivative on a uniform nodal grid
%
% Parameters:
%                k : Order of accuracy
%                m : Number of nodes
%               dx : Step size
%               nu : (Optional) Order of the derivative (default = 1)

    if nargin < 4
        nu = 1;
    end

    % Given as an integer type (int32(4), say), k, m or nu would turn the
    % arithmetic below into that of integers
    k = double(k); m = double(m); nu = double(nu);

    % Stencil size required for k-th order accuracy of the nu-th derivative:
    %   nu odd  -> len = k + nu
    %   nu even -> len = k + nu - 1
    len = k + 2*ceil(nu/2) - 1;

    % Validate inputs
    assert(k >= 2 && mod(k, 2) == 0, ...
        'k must be a positive even integer (got k=%d).', k);
    assert(nu >= 1 && mod(nu, 1) == 0, ...
        'nu must be a positive integer (got nu=%d).', nu);
    assert(len <= m, ...
        'Not enough cells for desired order of accuracy k=%d and derivative order nu=%d (got %d cells).', ...
        k, nu, m-1);

    m = m-1;
    n_rows = m+1;
    n_cols = n_rows;

    N = sparse(n_rows, n_cols);

    p = (len-1)/2; % Half-stencil size = number of boundary rows at each end

    % Centered stencil for the interior rows. The coefficients come from
    % Fornberg's recursion and not from a Vandermonde solve: that system is
    % badly conditioned for the wider stencils (the one-sided k = 8 rows lost
    % eight digits to it), and the rows then stopped summing to zero.
    coeffs = mole_weights(-p : p, nu);
    % A centered stencil is odd for an odd derivative and even for an even
    % one; impose that exactly, so the middle weight of an odd derivative
    % is a true zero instead of a stored 1e-16
    coeffs = (coeffs + (-1)^nu*fliplr(coeffs))/2;

    j = 1;
    for i = p+1 : n_rows-p
        N(i, j:j+len-1) = coeffs;
        j = j+1;
    end

    q = len; % len points are used for the boundaries
    A = sparse(p, q);
    for i = 1 : p % For each row of A, shifting the stencil to the right
        A(i, 1:q) = mole_weights((1-i) : (q-i), nu);
    end

    % Insert A into N (upper-left corner of N)
    N(1:p, 1:q) = A;

    % Permutation matrices
    Pp = fliplr(speye(p));
    Pq = fliplr(speye(q));
    % Construct boundary operator for lower-right corner of N.
    % Sign depends on derivative order: odd -> antisymmetric, even -> symmetric
    A = (-1)^nu * Pp*A*Pq;

    % Insert A' into N
    N(n_rows-p+1:n_rows, n_cols-q+1:n_cols) = A;

    % Scale N. With len = k + 2*ceil(nu/2) - 1 points, the centered rows are
    % of order k for all nu. The one-sided rows next to the two ends are of
    % order k for odd nu and of order k-1 for even nu.
    N = N/dx^nu;
end

function w = mole_weights(x, nu)
% Weights w such that sum(w.*f(x)) approximates the nu-th derivative of f
% at 0 with the highest order the nodes x allow. Fornberg, "Generation of
% finite difference formulas on arbitrarily spaced grids", Math. Comp. 51
% (1988).
    n = numel(x);
    C = zeros(nu+1, n); % Row s+1 holds the weights of the s-th derivative
    C(1, 1) = 1;
    c1 = 1;
    c4 = x(1);

    for i = 2 : n
        mn = min(i, nu+1);
        s = (1 : mn-1)';
        c2 = 1;
        c5 = c4;
        c4 = x(i);
        for j = 1 : i-1
            c3 = x(i)-x(j);
            c2 = c2*c3;
            if j == i-1
                C(2:mn, i) = c1*(s.*C(1:mn-1, i-1) - c5*C(2:mn, i-1))/c2;
                C(1, i) = -c1*c5*C(1, i-1)/c2;
            end
            C(2:mn, j) = (c4*C(2:mn, j) - s.*C(1:mn-1, j))/c3;
            C(1, j) = c4*C(1, j)/c3;
        end
        c1 = c2;
    end

    w = C(nu+1, :);
end
