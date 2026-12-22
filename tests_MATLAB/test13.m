% Tests for the curl operators (curl2DMatrix, curl3DMatrix)
%
%   1. Correct dimensions
%   2. The curl of a gradient vanishes identically
%   3. The 3D curl of a linear field is exact; the 2D one is checked by
%      polynomial exactness in test10

addpath('../mole_MATLAB')

tol = 1e-10;

% The checks are written as ~(... <= ...), so that a NaN fails them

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
    if ~(norm(C*G, inf) <= tol*norm(C, inf)*norm(G, inf))
        fprintf("Test FAILED! (curl of a gradient, 2-D, k = %d)\n", k);
        return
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
    if ~(norm(C*G, inf) <= tol*norm(C, inf)*norm(G, inf))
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
