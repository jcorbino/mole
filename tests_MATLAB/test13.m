% Tests for the curl operators (curl2DMatrix, curl3DMatrix, curl2D)
%
%   1. Correct dimensions
%   2. The curl of a gradient vanishes identically
%   3. The 3D curl of a linear field is exact; the 2D one is checked by
%      polynomial exactness in test10
%   4. curl2D, which takes the field as two functions, is exact for
%      polynomials of degree k: that fixes its sign

addpath('../mole_MATLAB')

tol = 1e-10;

% The checks are written as ~(... <= ...), so that a NaN fails them

% Infinity norm of a sparse matrix, and NaN if any of its entries is: in
% Octave the norm of a sparse matrix can skip a NaN
infnorm = @(A) norm(A, inf)+0*full(sum(A(:)));

for k = [2 4 6 8]
    % ---- 2D ----
    m = 2*k+1; n = 2*k+3;
    dx = 0.7; dy = 1.3;

    C = curl2DMatrix(k, m, dx, n, dy);
    Gx = grad(k, m, dx);
    Gy = grad(k, n, dy);
    % The gradient of a scalar living on the (m+2) x (n+2) points
    G = [kron(speye(n+2), Gx); kron(Gy, speye(m+2))];

    if ~isequal(size(C), [(m+1)*(n+1), (m+1)*(n+2)+(m+2)*(n+1)])
        fprintf("Test FAILED! (dimensions, 2-D, k = %d)\n", k);
        return
    end
    if ~(infnorm(C*G) <= tol*infnorm(C)*infnorm(G))
        fprintf("Test FAILED! (curl of a gradient, 2-D, k = %d)\n", k);
        return
    end

    % curl2D takes the field as two functions and returns dV/dx-dU/dy at
    % the cell centres, which is exact for polynomials of degree k
    dx = 0.5; dy = 0.25;
    [Xc, Yc] = ndgrid(dx/2 : dx : m*dx, dy/2 : dy : n*dy);
    for d = [1 k]
        C = curl2D(k, m, dx, n, dy, 0, m*dx, 0, n*dy, ...
                   @(x, y) 3*y.^d+x, @(x, y) 2*x.^d-y);
        exact = 2*d*Xc.^(d-1)-3*d*Yc.^(d-1);
        if ~isequal(size(C), [m n])
            fprintf("Test FAILED! (dimensions of curl2D, k = %d)\n", k);
            return
        end
        E = full(C)-exact;
        if ~(max(abs(E(:)))+0*sum(E(:)) <= 1e-9*max(abs(exact(:))))
            fprintf("Test FAILED! (curl2D of a polynomial field, k = %d)\n", k);
            return
        end
    end

    % ---- 3D ----
    m = 2*k+1; n = 2*k+2; o = 2*k+3;
    dx = 0.7; dy = 1.3; dz = 0.9;

    C = curl3DMatrix(k, m, dx, n, dy, o, dz);
    Gx = grad(k, m, dx);
    Gy = grad(k, n, dy);
    Gz = grad(k, o, dz);
    Im = speye(m+2); In = speye(n+2); Io = speye(o+2);
    G = [kron(kron(Io, In), Gx); kron(kron(Io, Gy), Im); kron(kron(Gz, In), Im)];

    sF = [(m+1)*(n+2)*(o+2), (m+2)*(n+1)*(o+2), (m+2)*(n+2)*(o+1)];
    sC = [(m+2)*(n+1)*(o+1), (m+1)*(n+2)*(o+1), (m+1)*(n+1)*(o+2)];
    if ~isequal(size(C), [sum(sC), sum(sF)])
        fprintf("Test FAILED! (dimensions, 3-D, k = %d)\n", k);
        return
    end
    if ~(infnorm(C*G) <= tol*infnorm(C)*infnorm(G))
        fprintf("Test FAILED! (curl of a gradient, 3-D, k = %d)\n", k);
        return
    end

    % F = (2y-z+1, 3z+x, x-4y+2), whose curl is (-7, -2, -1). Each component
    % lives on the faces across its own axis: nodes along that axis, centres
    % (with the two boundary points) along the others. ndgrid: x runs fastest.
    xf = (0:m)*dx; yf = (0:n)*dy; zf = (0:o)*dz;
    xc = [0 dx/2 : dx : m*dx-dx/2 m*dx];
    yc = [0 dy/2 : dy : n*dy-dy/2 n*dy];
    zc = [0 dz/2 : dz : o*dz-dz/2 o*dz];
    [~, Y, Z] = ndgrid(xf, yc, zc); Fx = 2*Y-Z+1;
    [X, ~, Z] = ndgrid(xc, yf, zc); Fy = 3*Z+X;
    [X, Y, ~] = ndgrid(xc, yc, zf); Fz = X-4*Y+2;
    c = C*[Fx(:); Fy(:); Fz(:)];
    exact = [-7*ones(sC(1), 1); -2*ones(sC(2), 1); -ones(sC(3), 1)];
    if ~(norm(c-exact, inf) <= 1e-9)
        fprintf("Test FAILED! (curl of a linear field, 3-D, k = %d)\n", k);
        return
    end
end

fprintf("Test PASSED!\n");
