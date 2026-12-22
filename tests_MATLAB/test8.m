% Structure and nullity of the PERIODIC operators (1D, 2D and 3D)
%
%   1. D, G and L annihilate a constant field, as in the default operators
%   2. The two boundary-node rows of a periodic divergence are identical --
%      they are the same physical point
%   3. A periodic gradient leaves the boundary columns empty: a periodic
%      problem carries no independent boundary unknowns

addpath('../mole_MATLAB')

tol = 1e-10;

% The checks are written as ~(... <= tol), so that a NaN fails them

% ---- 1D ----
for k = [2 4 6 8]
    m = 2*k+1;
    dx = 0.7;

    D = div(k, m, dx, 'periodic');
    G = grad(k, m, dx, 'periodic');
    L = lap(k, m, dx, 'periodic');

    if ~(norm(D*ones(m+1, 1)) <= tol) || ~(norm(G*ones(m+2, 1)) <= tol) || ...
       ~(norm(L*ones(m+2, 1)) <= tol)
        fprintf("Test FAILED! (nullity, 1-D, k = %d)\n", k);
        return
    end

    % The west and east boundary nodes are the same point, so the rows agree
    if ~(norm(full(D(1, :)-D(end, :))) <= tol)
        fprintf("Test FAILED! (boundary rows of D, k = %d)\n", k);
        return
    end

    % No independent boundary unknowns, so those columns are empty
    if ~(norm(full(G(:, 1))) <= tol) || ~(norm(full(G(:, end))) <= tol)
        fprintf("Test FAILED! (boundary columns of G, k = %d)\n", k);
        return
    end
end

% ---- 2D ----
for k = [2 4 6 8]
    m = 2*k+1;
    n = 2*k+3;
    dx = 0.7; dy = 1.3;

    D = div2D(k, m, dx, n, dy, 'periodic');
    G = grad2D(k, m, dx, n, dy, 'periodic');
    L = lap2D(k, m, dx, n, dy, 'periodic');

    nfaces = (m+1)*n+m*(n+1);
    ncells = (m+2)*(n+2);

    if ~isequal(size(D), [ncells nfaces]) || ~isequal(size(G), [nfaces ncells])
        fprintf("Test FAILED! (dimensions, 2-D, k = %d)\n", k);
        return
    end

    if ~(norm(D*ones(nfaces, 1)) <= tol) || ~(norm(G*ones(ncells, 1)) <= tol) || ...
       ~(norm(L*ones(ncells, 1)) <= tol)
        fprintf("Test FAILED! (nullity, 2-D, k = %d)\n", k);
        return
    end
end

% ---- 3D ----
for k = [2 4]
    m = 2*k+1;
    n = 2*k+2;
    o = 2*k+3;
    dx = 0.7; dy = 1.3; dz = 0.9;

    D = div3D(k, m, dx, n, dy, o, dz, 'periodic');
    G = grad3D(k, m, dx, n, dy, o, dz, 'periodic');

    nfaces = (m+1)*n*o+m*(n+1)*o+m*n*(o+1);
    ncells = (m+2)*(n+2)*(o+2);

    if ~isequal(size(D), [ncells nfaces]) || ~isequal(size(G), [nfaces ncells])
        fprintf("Test FAILED! (dimensions, 3-D, k = %d)\n", k);
        return
    end

    if ~(norm(D*ones(nfaces, 1)) <= tol) || ~(norm(G*ones(ncells, 1)) <= tol)
        fprintf("Test FAILED! (nullity, 3-D, k = %d)\n", k);
        return
    end
end

fprintf("Test PASSED!\n");
