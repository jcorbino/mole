% Accuracy test of the curvilinear operators (div2DCurv, grad2DCurv,
% lap2DCurv, neumann2DCurv, div3DCurv, grad3DCurv, lap3DCurv, neumann3DCurv)

addpath('../mole_MATLAB')

col2 = @(A) reshape(A', [], 1);
col3 = @(A) reshape(permute(A, [2 1 3]), [], 1);
tol = 1e-9;
% Largest magnitude, NaN if anything is: max alone skips a NaN. The checks
% below are all written as ~(... <= ...), so that a NaN fails them.
mx = @(A) full(max(abs(A(:)))+0*sum(A(:)));

for k = [2 4]
    % 1. On a Cartesian grid they are the Cartesian operators
    m = 2*k+5; n = 2*k+7; dx = 0.37; dy = 0.21;
    [X, Y] = meshgrid(1.3+dx*(0:m-1), -0.4+dy*(0:n-1));
    D = div2DCurv(k, X, Y); Dc = div2D(k, m-1, dx, n-1, dy);
    G = grad2DCurv(k, X, Y); Gc = grad2D(k, m-1, dx, n-1, dy);
    L = lap2DCurv(k, X, Y); Lc = lap2D(k, m-1, dx, n-1, dy);
    if ~(mx(D-Dc) <= tol) || ~(mx(G-Gc) <= tol) || ...
       ~(mx(L-Lc) <= tol) || ...
       nnz(D) ~= nnz(Dc) || nnz(G) ~= nnz(Gc) || nnz(L) ~= nnz(Lc)
        fprintf("Test FAILED! (Cartesian grid, 2-D, k = %d)\n", k);
        return
    end

    % 2. On any grid, however rough, they are exact for linear fields
    [I, J] = meshgrid(1:m, 1:n);
    X = X+0.2*dx*sin(12.9*I+78.2*J).*cos(3.7*I.*J);
    Y = Y+0.2*dy*cos(39.3*I-11.1*J).*sin(1.3*I+2.9*J.^2);
    [Xc, Yc, Xu, Yu, Xv, Yv] = grid2DCurv(k, X, Y);
    D = div2DCurv(k, X, Y);
    G = grad2DCurv(k, X, Y);
    L = lap2DCurv(k, X, Y);
    cells = false(m+1, n+1); cells(2:end-1, 2:end-1) = true;
    d = D*[col2(2+3*Xu-1.5*Yu); col2(-1+0.5*Xv+4*Yv)];
    g = G*col2(1.5+2*Xc-3*Yc);
    l = L*col2(1.5+2*Xc-3*Yc);
    if ~(mx(d(cells(:))-7) <= tol) || nnz(D(~cells(:), :)) || ...
       ~(mx(g-[2*ones(numel(Xu), 1); -3*ones(numel(Xv), 1)]) <= tol) || ...
       ~(mx(l) <= tol*mx(L)) || nnz(L(~cells(:), :))
        fprintf("Test FAILED! (linear fields, 2-D, k = %d)\n", k);
        return
    end

    % The Neumann operator: robinBC2D on a Cartesian grid, and the exact
    % normal derivative of a linear field on a rough grid whose boundary
    % is a parallelogram
    [X, Y] = meshgrid(1.3+dx*(0:m-1), -0.4+dy*(0:n-1));
    N = neumann2DCurv(k, X, Y, 1.7); Nc = robinBC2D(k, m-1, dx, n-1, dy, 0, 1.7);
    [S, T] = meshgrid(linspace(0, 1, m), linspace(0, 1, n));
    W = 0.5*S.*(1-S).*T.*(1-T);
    S = S+W.*sin(12.9*I+78.2*J); T = T+W.*cos(39.3*I-11.1*J);
    X = 2*S+0.6*T; Y = 0.3*S+1.5*T;
    [Xc, Yc] = grid2DCurv(k, X, Y);
    d = reshape(neumann2DCurv(k, X, Y)*col2(1.5+2*Xc-3*Yc), m+1, n+1)';
    e = zeros(n+1, m+1);
    e(:, 1) = -[2 -3]*[1.5; -0.6]/norm([1.5 -0.6]); e(:, end) = -e(:, 1);
    e(1, :) = -[2 -3]*[-0.3; 2]/norm([-0.3 2]); e(end, :) = -e(1, :);
    if ~(mx(N-Nc) <= tol) || nnz(N) ~= nnz(Nc) || ~(mx(d-e) <= tol)
        fprintf("Test FAILED! (Neumann operator, 2-D, k = %d)\n", k);
        return
    end

    % 3. On a smooth grid they converge with order k
    err = zeros(2, 2);
    N = [41 81];
    for r = 1 : 2
        [S, T] = meshgrid(linspace(0, 1, N(r)), linspace(0, 1, N(r)+2));
        X = (1+S).*cos(0.5*pi*T)+0.05*sin(3*T);
        Y = (1+S).*sin(0.5*pi*T)+0.05*cos(2*S);
        [Xc, Yc, Xu, Yu, Xv, Yv] = grid2DCurv(k, X, Y);
        d = div2DCurv(k, X, Y)*[col2(sin(1.3*Xu+0.7*Yu)); col2(cos(0.9*Xv-1.1*Yv))];
        d = reshape(d, N(r)+1, N(r)+3)';
        e = d-(1.3*cos(1.3*Xc+0.7*Yc)+1.1*sin(0.9*Xc-1.1*Yc));
        err(1, r) = mx(e(2:end-1, 2:end-1));
        g = grad2DCurv(k, X, Y)*col2(exp(0.5*Xc).*sin(1.2*Yc+0.3));
        e = g-[col2(0.5*exp(0.5*Xu).*sin(1.2*Yu+0.3)); col2(1.2*exp(0.5*Xv).*cos(1.2*Yv+0.3))];
        err(2, r) = mx(e);
    end
    if ~all(log2(err(:, 1)./err(:, 2)) >= k-0.5)
        fprintf("Test FAILED! (order of accuracy, 2-D, k = %d)\n", k);
        return
    end

    % 4. Poisson's equation on a quarter annulus, where the grid turns by
    % 90 degrees: the Laplacian stays definite, and converges with order k
    err = zeros(1, 2);
    N = [20 40];
    for r = 1 : 2
        [S, T] = meshgrid(linspace(1, 2, N(r)), linspace(0, pi/2, N(r)));
        X = S.*cos(T);
        Y = S.*sin(T);
        [Xc, Yc] = grid2DCurv(k, X, Y);
        BC = robinBC2D(k, N(r)-1, 1, N(r)-1, 1, 1, 0);
        L = lap2DCurv(k, X, Y);
        inner = ~any(BC, 2);
        exact = col2(exp(0.5*Xc).*sin(1.2*Yc+0.3));
        rhs = -1.19*exact;
        rhs(~inner) = exact(~inner);
        err(r) = mx((L+BC)\rhs-exact);
        if r == 1 && ~(max(real(eig(full(L(inner, inner))))) < 0)
            fprintf("Test FAILED! (spectrum of the Laplacian, k = %d)\n", k);
            return
        end
    end
    if ~(log2(err(1)/err(2)) >= k-0.5)
        fprintf("Test FAILED! (Poisson's equation, 2-D, k = %d)\n", k);
        return
    end
end

% 3-D, second order
k = 2;
m = 7; n = 8; o = 6; dx = 0.37; dy = 0.21; dz = 0.5;
[X, Y, Z] = meshgrid(1.3+dx*(0:m-1), -0.4+dy*(0:n-1), 2+dz*(0:o-1));
D = div3DCurv(k, X, Y, Z); Dc = div3D(k, m-1, dx, n-1, dy, o-1, dz);
G = grad3DCurv(k, X, Y, Z); Gc = grad3D(k, m-1, dx, n-1, dy, o-1, dz);
L = lap3DCurv(k, X, Y, Z); Lc = lap3D(k, m-1, dx, n-1, dy, o-1, dz);
if ~(mx(D-Dc) <= tol) || ~(mx(G-Gc) <= tol) || ...
   ~(mx(L-Lc) <= tol) || ...
   nnz(D) ~= nnz(Dc) || nnz(G) ~= nnz(Gc) || nnz(L) ~= nnz(Lc)
    fprintf("Test FAILED! (Cartesian grid, 3-D)\n");
    return
end

N = neumann3DCurv(k, X, Y, Z, 1.7); Nc = robinBC3D(k, m-1, dx, n-1, dy, o-1, dz, 0, 1.7);
if ~(mx(N-Nc) <= tol) || nnz(N) ~= nnz(Nc)
    fprintf("Test FAILED! (Neumann operator, 3-D)\n");
    return
end

[I, J, K] = meshgrid(1:m, 1:n, 1:o);
X = X+0.2*dx*sin(12.9*I+78.2*J+3.1*K);
Y = Y+0.2*dy*cos(39.3*I-11.1*J+K.^2);
Z = Z+0.2*dz*sin(5.1*I.*K+2.9*J.^2);
[Xc, Yc, Zc, Xu, Yu, Zu, Xv, Yv, Zv, Xw, Yw, Zw] = grid3DCurv(k, X, Y, Z);
D = div3DCurv(k, X, Y, Z);
G = grad3DCurv(k, X, Y, Z);
L = lap3DCurv(k, X, Y, Z);
cells = false(m+1, n+1, o+1); cells(2:end-1, 2:end-1, 2:end-1) = true;
d = D*[col3(2+3*Xu-1.5*Yu+0.7*Zu); col3(-1+0.5*Xv+4*Yv-2*Zv); col3(1-Xw+2*Yw-5*Zw)];
g = G*col3(1.5+2*Xc-3*Yc+0.5*Zc);
l = L*col3(1.5+2*Xc-3*Yc+0.5*Zc);
if ~(mx(d(cells(:))-2) <= tol) || nnz(D(~cells(:), :)) || ...
   ~(mx(g-[2*ones(numel(Xu), 1); -3*ones(numel(Xv), 1); 0.5*ones(numel(Xw), 1)]) <= tol) || ...
   ~(mx(l) <= tol*mx(L)) || nnz(L(~cells(:), :))
    fprintf("Test FAILED! (linear fields, 3-D)\n");
    return
end

% The Neumann operator on a rough grid whose boundary is a parallelepiped:
% the exact normal derivative of a linear field. Edges and corners follow
% robinBC3D: the zeta faces own theirs, then the eta faces, then the xi faces.
[S, T, V] = meshgrid(linspace(0, 1, m), linspace(0, 1, n), linspace(0, 1, o));
W = 0.5*S.*(1-S).*T.*(1-T).*V.*(1-V);
S = S+W.*sin(12.9*I+78.2*J+3.1*K);
T = T+W.*cos(39.3*I-11.1*J+K.^2);
V = V+W.*sin(5.1*I.*K+2.9*J.^2);
A = [2 0.6 0.2; 0.3 1.5 -0.4; 0.1 0.5 1.2]; % Columns: the edges along xi, eta, zeta
X = A(1, 1)*S+A(1, 2)*T+A(1, 3)*V;
Y = A(2, 1)*S+A(2, 2)*T+A(2, 3)*V;
Z = A(3, 1)*S+A(3, 2)*T+A(3, 3)*V;
[Xc, Yc, Zc] = grid3DCurv(k, X, Y, Z);
d = reshape(neumann3DCurv(k, X, Y, Z)*col3(1.5+2*Xc-3*Yc+0.5*Zc), m+1, n+1, o+1);
% Outward normals of the faces xi = 1, eta = 1 and zeta = 1
nxi = cross(A(:, 2), A(:, 3)); nxi = nxi/norm(nxi)*sign(nxi'*A(:, 1));
net = cross(A(:, 3), A(:, 1)); net = net/norm(net)*sign(net'*A(:, 2));
nze = cross(A(:, 1), A(:, 2)); nze = nze/norm(nze)*sign(nze'*A(:, 3));
e = zeros(m+1, n+1, o+1);
e(1, :, :) = -[2 -3 0.5]*nxi; e(end, :, :) = [2 -3 0.5]*nxi;
e(:, 1, :) = -[2 -3 0.5]*net; e(:, end, :) = [2 -3 0.5]*net;
e(:, :, 1) = -[2 -3 0.5]*nze; e(:, :, end) = [2 -3 0.5]*nze;
if ~(mx(d-e) <= tol)
    fprintf("Test FAILED! (Neumann operator on a rough grid, 3-D)\n");
    return
end

fprintf("Test PASSED!\n");
