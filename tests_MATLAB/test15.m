% Tests for the nodal operators (nodal, nodal2D, nodal3D, nodal2DCurv,
% nodal3DCurv)
%
%   1. nodal differentiates every polynomial up to degree k exactly, at every
%      node, for the first and the second derivative
%   2. nodal2D and nodal3D are exact for a polynomial of degree k in each
%      variable
%   3. The curvilinear ones are exact for linear fields on a rough grid, and
%      converge with order k on a smooth one

addpath('../mole_MATLAB')

tol = 1e-9;

% The checks are written as ~(... <= ...), so that a NaN fails them

for k = [2 4 6 8]
    % ---- 1D ----
    m = 2*k+5;                 % Number of nodes
    dx = 1/(m-1);
    x = (0 : m-1)'*dx;
    N1 = nodal(k, m, dx);
    N2 = nodal(k, m, dx, 2);
    % Every error is kept, and not just the largest so far: max skips a NaN
    worst = zeros(2, k+1);
    for p = 0 : k
        worst(1, p+1) = norm(N1*x.^p-p*x.^max(p-1, 0)*(p > 0), inf);
        worst(2, p+1) = norm(N2*x.^p-p*(p-1)*x.^max(p-2, 0)*(p > 1), inf);
    end
    if ~all(worst(:) <= tol)
        fprintf("Test FAILED! (polynomial exactness, 1-D, k = %d)\n", k);
        return
    end

    % ---- 2D: f = x^k + x*y^(k-1) ----
    m = 2*k+2; n = 2*k+4;
    dx = 1/(m-1); dy = 1/(n-1);
    [X, Y] = ndgrid((0:m-1)*dx, (0:n-1)*dy);
    N = nodal2D(k, m, dx, n, dy);
    f = X.^k+X.*Y.^(k-1);
    exact = [k*X(:).^(k-1)+Y(:).^(k-1); (k-1)*X(:).*Y(:).^(k-2)];
    if ~isequal(size(N), [2*m*n, m*n]) || ~(norm(N*f(:)-exact, inf) <= tol)
        fprintf("Test FAILED! (polynomial exactness, 2-D, k = %d)\n", k);
        return
    end
end

% ---- 3D: f = x^k + y^k + z^k + x*y*z ----
for k = [2 4]
    m = 2*k+2; n = 2*k+3; o = 2*k+4;
    dx = 1/(m-1); dy = 1/(n-1); dz = 1/(o-1);
    [X, Y, Z] = ndgrid((0:m-1)*dx, (0:n-1)*dy, (0:o-1)*dz);
    N = nodal3D(k, m, dx, n, dy, o, dz);
    f = X.^k+Y.^k+Z.^k+X.*Y.*Z;
    exact = [k*X(:).^(k-1)+Y(:).*Z(:); k*Y(:).^(k-1)+X(:).*Z(:); k*Z(:).^(k-1)+X(:).*Y(:)];
    if ~isequal(size(N), [3*m*n*o, m*n*o]) || ~(norm(N*f(:)-exact, inf) <= tol)
        fprintf("Test FAILED! (polynomial exactness, 3-D, k = %d)\n", k);
        return
    end
end

% ---- Curvilinear, 2D. The grids are meshgrid arrays, as the operators take,
% and the fields are flattened with x running fastest
col2 = @(A) reshape(A', [], 1);
col3 = @(A) reshape(permute(A, [2 1 3]), [], 1);
for k = [2 4]
    % Linear field on a rough grid
    m = 2*k+5; n = 2*k+7;
    [I, J] = meshgrid(1:m, 1:n);
    X = 0.37*I+0.07*sin(12.9*I+78.2*J);
    Y = 0.21*J+0.04*cos(39.3*I-11.1*J);
    [Nx, Ny] = nodal2DCurv(k, X, Y);
    f = col2(1.5+2*X-3*Y);
    if ~(norm(Nx*f-2, inf) <= tol) || ~(norm(Ny*f+3, inf) <= tol)
        fprintf("Test FAILED! (linear field, curvilinear 2-D, k = %d)\n", k);
        return
    end

    % Order of accuracy on a smooth grid
    err = zeros(2, 2);
    ns = [41 81];
    for r = 1 : 2
        [S, T] = meshgrid(linspace(0, 1, ns(r)), linspace(0, 1, ns(r)+2));
        X = (1+S).*cos(0.5*pi*T)+0.05*sin(3*T);
        Y = (1+S).*sin(0.5*pi*T)+0.05*cos(2*S);
        [Nx, Ny] = nodal2DCurv(k, X, Y);
        f = col2(exp(0.5*X).*sin(1.2*Y+0.3));
        err(1, r) = norm(Nx*f-0.5*f, inf);
        err(2, r) = norm(Ny*f-col2(1.2*exp(0.5*X).*cos(1.2*Y+0.3)), inf);
    end
    if ~all(log2(err(:, 1)./err(:, 2)) >= k-0.5)
        fprintf("Test FAILED! (order of accuracy, curvilinear 2-D, k = %d)\n", k);
        return
    end
end

% ---- Curvilinear, 3D: linear field on a rough grid ----
k = 2;
m = 7; n = 8; o = 6;
[I, J, K] = meshgrid(1:m, 1:n, 1:o);
X = 0.37*I+0.07*sin(12.9*I+78.2*J+3.1*K);
Y = 0.21*J+0.04*cos(39.3*I-11.1*J+K.^2);
Z = 0.5*K+0.1*sin(5.1*I.*K+2.9*J.^2);
[Nx, Ny, Nz] = nodal3DCurv(k, X, Y, Z);
f = col3(1.5+2*X-3*Y+0.5*Z);
if ~(norm(Nx*f-2, inf) <= tol) || ~(norm(Ny*f+3, inf) <= tol) || ...
   ~(norm(Nz*f-0.5, inf) <= tol)
    fprintf("Test FAILED! (linear field, curvilinear 3-D)\n");
    return
end

fprintf("Test PASSED!\n");
