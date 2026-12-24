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

    % With xi reversed the grid is left-handed, and the normal is still
    % the outward one
    [Xc, Yc] = grid2DCurv(k, fliplr(X), fliplr(Y));
    d = reshape(neumann2DCurv(k, fliplr(X), fliplr(Y))*col2(1.5+2*Xc-3*Yc), m+1, n+1)';
    if ~(mx(d-fliplr(e)) <= tol)
        fprintf("Test FAILED! (Neumann operator, left-handed grid, 2-D, k = %d)\n", k);
        return
    end

    % The discrete Gauss theorem. The normal derivative that neumann2DCurv
    % gives on a boundary edge is the flux that lap2DCurv takes the
    % divergence of, so the Laplacian of any field, added over the cells,
    % is its normal derivative added over the boundary: with the weights
    % of the mimetic divergence, on a sheared grid, where the area of the
    % cells and the length of their edges are known
    A = [2 0.6; 0.3 1.5]; % Columns: the sides along xi and along eta
    [S, T] = meshgrid(linspace(0, 1, m), linspace(0, 1, n));
    X = A(1, 1)*S+A(1, 2)*T; Y = A(2, 1)*S+A(2, 2)*T;
    [Xc, Yc] = grid2DCurv(k, X, Y);
    f = col2(exp(0.5*Xc).*sin(1.2*Yc+0.3));
    l = reshape(lap2DCurv(k, X, Y)*f, m+1, n+1);
    d = reshape(neumann2DCurv(k, X, Y)*f, m+1, n+1);
    qa = weightsQ(k, m-1, 1); qa([1 end]) = 0;
    qb = weightsQ(k, n-1, 1); qb([1 end]) = 0;
    inside = abs(det(A))/((m-1)*(n-1))*(qa'*l*qb);
    around = norm(A(:, 2))/(n-1)*((d(1, :)+d(end, :))*qb) ...
            +norm(A(:, 1))/(m-1)*(qa'*(d(:, 1)+d(:, end)));
    if ~(abs(inside-around) <= tol*abs(around))
        fprintf("Test FAILED! (Gauss theorem, 2-D, k = %d)\n", k);
        return
    end

    % 3. On a smooth grid they converge with order k
    err = zeros(3, 2);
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

        % The normal derivative at the boundary points. The normal is that
        % of the mapping: across the tangent to the boundary, outwards
        d = reshape(neumann2DCurv(k, X, Y)*col2(exp(0.5*Xc).*sin(1.2*Yc+0.3)), N(r)+1, N(r)+3)';
        [S, T] = meshgrid([0, (0.5 : N(r)-1.5)/(N(r)-1), 1], [0, (0.5 : N(r)+0.5)/(N(r)+1), 1]);
        xs = cos(0.5*pi*T); ys = sin(0.5*pi*T)-0.1*sin(2*S);
        xt = -0.5*pi*(1+S).*sin(0.5*pi*T)+0.15*cos(3*T); yt = 0.5*pi*(1+S).*cos(0.5*pi*T);
        nx = zeros(size(S)); ny = nx;
        nx(:, 1) = -yt(:, 1); ny(:, 1) = xt(:, 1);
        nx(:, end) = yt(:, end); ny(:, end) = -xt(:, end);
        nx(1, :) = ys(1, :); ny(1, :) = -xs(1, :);
        nx(end, :) = -ys(end, :); ny(end, :) = xs(end, :);
        len = hypot(nx, ny); len(len == 0) = 1;
        e = d-(nx.*0.5.*exp(0.5*Xc).*sin(1.2*Yc+0.3)+ny.*1.2.*exp(0.5*Xc).*cos(1.2*Yc+0.3))./len;
        err(3, r) = mx(e);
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

    % 5. Poisson's equation on a parallelogram sheared by 45 degrees, as
    % many cells along xi as along eta, so that every node lies right above
    % the next one of the row below. The values are given on the side
    % eta = 0 and the normal derivative on the other three: the Laplacian
    % stays definite, and converges with order k
    err = zeros(1, 2);
    N = [21 41];
    for r = 1 : 2
        [S, T] = meshgrid(linspace(0, 1, N(r)), linspace(0, 1, N(r)));
        X = S+T;
        Y = T;
        [Xc, Yc] = grid2DCurv(k, X, Y);
        A = lap2DCurv(k, X, Y)+neumann2DCurv(k, X, Y);
        exact = col2(sin(pi*Xc).*sin(pi*Yc));
        % Outward normals: (0, 1) on eta = 1, and (-1, 1)/sqrt(2) on xi = 0
        nx = zeros(N(r)+1); ny = nx;
        nx(:, 1) = -1/sqrt(2); ny(:, 1) = 1/sqrt(2);
        nx(:, end) = 1/sqrt(2); ny(:, end) = -1/sqrt(2);
        nx(end, :) = 0; ny(end, :) = 1;
        rhs = col2(nx.*pi.*cos(pi*Xc).*sin(pi*Yc)+ny.*pi.*sin(pi*Xc).*cos(pi*Yc));
        inner = false(N(r)+1); inner(2:end-1, 2:end-1) = true; inner = col2(inner);
        given = false(N(r)+1); given(1, :) = true; given = col2(given);
        I = speye(numel(exact));
        A(given, :) = I(given, :);
        rhs(inner) = -2*pi^2*exact(inner);
        rhs(given) = exact(given);
        err(r) = mx(A\rhs-exact);
        if r == 1
            % The Laplacian on the cells, once the boundary rows have
            % given the boundary values in terms of the others
            B = full(A(~inner, :));
            w = eig(full(A(inner, inner))-full(A(inner, ~inner))*(B(:, ~inner)\B(:, inner)));
            if ~(max(real(w)) < 0)
                fprintf("Test FAILED! (spectrum with the normal derivative, k = %d)\n", k);
                return
            end
        end
    end
    if ~(log2(err(1)/err(2)) >= k-0.5)
        fprintf("Test FAILED! (Poisson's equation, sheared grid, 2-D, k = %d)\n", k);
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

% With xi reversed the grid is left-handed, and the normal is still the
% outward one
Xl = flip(X, 2); Yl = flip(Y, 2); Zl = flip(Z, 2);
[Xc, Yc, Zc] = grid3DCurv(k, Xl, Yl, Zl);
d = reshape(neumann3DCurv(k, Xl, Yl, Zl)*col3(1.5+2*Xc-3*Yc+0.5*Zc), m+1, n+1, o+1);
if ~(mx(d-flip(e, 1)) <= tol)
    fprintf("Test FAILED! (Neumann operator on a left-handed grid, 3-D)\n");
    return
end

% The discrete Gauss theorem on a sheared grid (see the 2-D one)
[S, T, V] = meshgrid(linspace(0, 1, m), linspace(0, 1, n), linspace(0, 1, o));
X = A(1, 1)*S+A(1, 2)*T+A(1, 3)*V;
Y = A(2, 1)*S+A(2, 2)*T+A(2, 3)*V;
Z = A(3, 1)*S+A(3, 2)*T+A(3, 3)*V;
[Xc, Yc, Zc] = grid3DCurv(k, X, Y, Z);
f = col3(exp(0.5*Xc).*sin(1.2*Yc+0.3).*cos(0.8*Zc));
l = reshape(lap3DCurv(k, X, Y, Z)*f, m+1, n+1, o+1);
d = reshape(neumann3DCurv(k, X, Y, Z)*f, m+1, n+1, o+1);
qa = weightsQ(k, m-1, 1); qa([1 end]) = 0;
qb = weightsQ(k, n-1, 1); qb([1 end]) = 0;
qc = weightsQ(k, o-1, 1); qc([1 end]) = 0;
% Sum over the cells of a slab normal to xi, to eta and to zeta
sxi = @(F) qb'*squeeze(F)*qc; seta = @(F) qa'*squeeze(F)*qc; szeta = @(F) qa'*F*qb;
inside = 0;
for i = 2 : m
    inside = inside+qa(i)*sxi(l(i, :, :));
end
inside = abs(det(A))/((m-1)*(n-1)*(o-1))*inside;
around = norm(cross(A(:, 2), A(:, 3)))/((n-1)*(o-1))*sxi(d(1, :, :)+d(end, :, :)) ...
        +norm(cross(A(:, 3), A(:, 1)))/((m-1)*(o-1))*seta(d(:, 1, :)+d(:, end, :)) ...
        +norm(cross(A(:, 1), A(:, 2)))/((m-1)*(n-1))*szeta(d(:, :, 1)+d(:, :, end));
if ~(abs(inside-around) <= tol*abs(around))
    fprintf("Test FAILED! (Gauss theorem, 3-D)\n");
    return
end

fprintf("Test PASSED!\n");
