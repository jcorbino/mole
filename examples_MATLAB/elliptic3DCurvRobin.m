% Solves the 3D Poisson equation with Robin boundary conditions on a
% quarter of a cylindrical shell, using the curvilinear mimetic Laplacian
% and the curvilinear mimetic Neumann operator
clc
close all

addpath('../mole_MATLAB')

% Parameters
k = 2;  % Order of accuracy
m = 20; % Number of cells along the xi-axis, the radius (at least 2k+1)
n = 20; % Number of cells along the eta-axis, the angle (at least 2k+1)
o = 20; % Number of cells along the zeta-axis, the height (at least 2k+1)
a = 1;  % Dirichlet coefficient
b = 1;  % Neumann coefficient

% Exact solution, its gradient and its Laplacian
F = @(X, Y, Z) sin(pi*X).*sin(pi*Y).*sin(pi*Z);
Fx = @(X, Y, Z) pi*cos(pi*X).*sin(pi*Y).*sin(pi*Z);
Fy = @(X, Y, Z) pi*sin(pi*X).*cos(pi*Y).*sin(pi*Z);
Fz = @(X, Y, Z) pi*sin(pi*X).*sin(pi*Y).*cos(pi*Z);
f = @(X, Y, Z) -3*pi^2*sin(pi*X).*sin(pi*Y).*sin(pi*Z);

% Quarter of a cylindrical shell: the nodes, one more than cells per axis
[R, T, Z] = meshgrid(linspace(1, 2, m+1), linspace(0, pi/2, n+1), linspace(0, 1, o+1));
X = R.*cos(T);
Y = R.*sin(T);

% Centers of the staggered grid: where the solution lives
[Xc, Yc, Zc] = grid3DCurv(k, X, Y, Z);

% Curvilinear mimetic Laplacian with the boundary condition
% a*u + b*du/dn = g, n being the outward normal of the boundary
BC = robinBC3D(k, m, 1, n, 1, o, 1, a, 0)+neumann3DCurv(k, X, Y, Z, b);
L = lap3DCurv(k, X, Y, Z)+BC;

% Outward normal at the boundary points: radial on the two curved walls,
% across the two flat walls, and vertical on the bottom and on the top. The
% edges and the corners go with the bottom and the top first, and with the
% flat walls next.
Rc = hypot(Xc, Yc);
Nx = zeros(n+2, m+2, o+2);
Ny = zeros(n+2, m+2, o+2);
Nz = zeros(n+2, m+2, o+2);
Nx(:, 1, :) = -Xc(:, 1, :)./Rc(:, 1, :);       % Inner wall
Ny(:, 1, :) = -Yc(:, 1, :)./Rc(:, 1, :);
Nx(:, end, :) = Xc(:, end, :)./Rc(:, end, :);  % Outer wall
Ny(:, end, :) = Yc(:, end, :)./Rc(:, end, :);
Nx(1, :, :) = 0;                               % Wall on the plane y = 0
Ny(1, :, :) = -1;
Nx(end, :, :) = -1;                            % Wall on the plane x = 0
Ny(end, :, :) = 0;
Nx(:, :, [1 end]) = 0;                         % Bottom and top
Ny(:, :, [1 end]) = 0;
Nz(:, :, 1) = -1;
Nz(:, :, end) = 1;

% Right-hand side: f at the cell centers, g on the boundary
RHS = reshape(permute(f(Xc, Yc, Zc), [2 1 3]), [], 1);
g = a*F(Xc, Yc, Zc)+b*(Nx.*Fx(Xc, Yc, Zc)+Ny.*Fy(Xc, Yc, Zc)+Nz.*Fz(Xc, Yc, Zc));
g = reshape(permute(g, [2 1 3]), [], 1);
exact = reshape(permute(F(Xc, Yc, Zc), [2 1 3]), [], 1);
bdry = any(BC, 2);
RHS(bdry) = g(bdry);

% Iteratively solve the system of linear equations, preconditioned with the
% second-order operator: its incomplete factorization is stable for every
% k, that of L itself is not for k = 8
P = lap3DCurv(2, X, Y, Z)+robinBC3D(2, m, 1, n, 1, o, 1, a, 0) ...
                         +neumann3DCurv(2, X, Y, Z, b);
[Lf, Uf] = ilu(P, struct('type', 'nofill'));
[U, flag] = bicgstab(L, RHS, 1e-10, 1000, Lf, Uf);
if flag ~= 0
    warning('The iterative solver did not converge (flag = %d)', flag);
end
U = permute(reshape(U, m+2, n+2, o+2), [2 1 3]);

E = U-F(Xc, Yc, Zc);
fprintf('Maximum error: %.2e\n', max(abs(E(:))))

% Plot the grid: three of its surfaces
figure
set(gcf, 'Color', 'w')
j = round(n/2)+1;
mesh(squeeze(X(j, :, :)), squeeze(Y(j, :, :)), squeeze(Z(j, :, :)), 'EdgeColor', 'k')
hold on
i = round(m/2)+1;
mesh(squeeze(X(:, i, :)), squeeze(Y(:, i, :)), squeeze(Z(:, i, :)), 'EdgeColor', 'b')
l = round(o/2)+1;
mesh(X(:, :, l), Y(:, :, l), Z(:, :, l), 'EdgeColor', 'r')
hold off
title('Grid')
xlabel('x')
ylabel('y')
zlabel('z')
axis equal

% Plot the exact solution, the approximation and the error
figure
set(gcf, 'Color', 'w')
subplot(1, 3, 1)
scatter3(Xc(:), Yc(:), Zc(:), 30, F(Xc(:), Yc(:), Zc(:)), 'Filled')
title('Exact')
xlabel('x')
ylabel('y')
zlabel('z')
axis equal
colorbar
subplot(1, 3, 2)
scatter3(Xc(:), Yc(:), Zc(:), 30, U(:), 'Filled')
title(['Approximation, k = ' num2str(k)])
xlabel('x')
ylabel('y')
zlabel('z')
axis equal
colorbar
subplot(1, 3, 3)
scatter3(Xc(:), Yc(:), Zc(:), 30, E(:), 'Filled')
title('Error')
xlabel('x')
ylabel('y')
zlabel('z')
axis equal
colorbar
