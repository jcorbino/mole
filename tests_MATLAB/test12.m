% Tests for the 3D operators, which the rest of the suite does not reach
%
%   1. Correct dimensions for the divergence, the gradient and the Laplacian
%   2. Constants are annihilated
%   3. div(grad(.)) agrees with lap3D
%   4. The 3D Laplacian recovers lap(x^2 + y^2 + z^2) = 6 on the interior,
%      which is exact for every order of accuracy

addpath('../mole_MATLAB')

tol = 1e-10;

% The checks are written as ~(... <= tol), so that a NaN fails them

% Infinity norm of a sparse matrix, and NaN if any of its entries is: in
% Octave the norm of a sparse matrix can skip a NaN
infnorm = @(A) norm(A, inf)+0*full(sum(A(:)));

for k = [2 4 6 8]
    m = 2*k+1;
    n = 2*k+2;
    o = 2*k+3;
    dx = 0.7; dy = 1.3; dz = 0.9;

    D = div3D(k, m, dx, n, dy, o, dz);
    G = grad3D(k, m, dx, n, dy, o, dz);
    L = lap3D(k, m, dx, n, dy, o, dz);

    nfaces = (m+1)*n*o+m*(n+1)*o+m*n*(o+1);
    ncells = (m+2)*(n+2)*(o+2);

    % ---- Dimensions ----
    if ~isequal(size(D), [ncells nfaces]) || ~isequal(size(G), [nfaces ncells]) || ...
       ~isequal(size(L), [ncells ncells])
        fprintf("Test FAILED! (dimensions, k = %d)\n", k);
        return
    end

    % ---- Nullity ----
    if ~(norm(D*ones(nfaces, 1)) <= tol) || ~(norm(G*ones(ncells, 1)) <= tol) || ...
       ~(norm(L*ones(ncells, 1)) <= tol)
        fprintf("Test FAILED! (nullity, k = %d)\n", k);
        return
    end

    % ---- L is exactly div(grad(.)) ----
    if ~(infnorm(D*G-L) <= tol)
        fprintf("Test FAILED! (L against D*G, k = %d)\n", k);
        return
    end
end

% ---- lap(x^2 + y^2 + z^2) = 6, exact at any order ----
k = 4;
m = 12; n = 12; o = 12;
dx = 1/m; dy = 1/n; dz = 1/o;

L = lap3D(k, m, dx, n, dy, o, dz);

% Cell-space coordinates: boundary node, the centres, boundary node.
% ndgrid, so that x runs fastest, then y, then z.
[X, Y, Z] = ndgrid([0 dx/2 : dx : 1-dx/2 1], [0 dy/2 : dy : 1-dy/2 1], ...
                   [0 dz/2 : dz : 1-dz/2 1]);
r = reshape(L*(X(:).^2+Y(:).^2+Z(:).^2), m+2, n+2, o+2);

% Interior only: the boundary rows are placeholders for a BC operator
r = r(2:end-1, 2:end-1, 2:end-1);
if ~(norm(r(:)-6, inf) <= 1e-8)
    fprintf("Test FAILED! (Laplacian of a quadratic)\n");
    return
end

fprintf("Test PASSED!\n");
