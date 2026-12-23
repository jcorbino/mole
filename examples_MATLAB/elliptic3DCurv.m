% Solves the 3D Poisson equation with Dirichlet boundary conditions on a
% wavy grid, using the curvilinear mimetic Laplacian
clc
close all

addpath('../mole_MATLAB')

% Parameters
k = 4;  % Order of accuracy
m = 2*k+1; % Number of cells along the xi-axis (at least 2k+1)
n = m; % Number of cells along the eta-axis (at least 2k+1)
o = n; % Number of cells along the zeta-axis (at least 2k+1)

% Exact solution and its Laplacian
F = @(X, Y, Z) sin(pi*X).*sin(pi*Y).*sin(pi*Z);
f = @(X, Y, Z) -3*pi^2*sin(pi*X).*sin(pi*Y).*sin(pi*Z);

% Wavy grid on the unit cube: the nodes, one more than cells per axis
[X, Y, Z] = meshgrid(linspace(0, 1, m+1), linspace(0, 1, n+1), linspace(0, 1, o+1));
W = 0.1*sin(2*pi*X).*sin(2*pi*Y).*sin(2*pi*Z);
X = X+W;
Y = Y+W;
Z = Z+W;

% Centers of the staggered grid: where the solution lives
[Xc, Yc, Zc] = grid3DCurv(k, X, Y, Z);

% Curvilinear mimetic Laplacian with Dirichlet boundary conditions
BC = robinBC3D(k, m, 1, n, 1, o, 1, 1, 0);
L = lap3DCurv(k, X, Y, Z)+BC;

% Right-hand side: f at the cell centers, the solution on the boundary
RHS = reshape(permute(f(Xc, Yc, Zc), [2 1 3]), [], 1);
exact = reshape(permute(F(Xc, Yc, Zc), [2 1 3]), [], 1);
bdry = any(BC, 2);
RHS(bdry) = exact(bdry);

% Iteratively solve the system of linear equations.
[Lf, Uf] = ilu(L, struct('type', 'nofill'));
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
