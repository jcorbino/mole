% Solves the 2D Poisson equation with Dirichlet boundary conditions on a
% wavy grid, using the curvilinear mimetic Laplacian
clc
close all

addpath('../mole_MATLAB')

% Parameters
k = 4;  % Order of accuracy
m = 40; % Number of cells along the xi-axis (at least 2k+1)
n = 40; % Number of cells along the eta-axis (at least 2k+1)

% Exact solution and its Laplacian
F = @(X, Y) sin(pi*X).*sin(pi*Y);
f = @(X, Y) -2*pi^2*sin(pi*X).*sin(pi*Y);

% Wavy grid on the unit square: the nodes, one more than cells per axis
[X, Y] = meshgrid(linspace(0, 1, m+1), linspace(0, 1, n+1));
W = 0.06*sin(2*pi*X).*sin(2*pi*Y);
X = X+W;
Y = Y+W;

% Centers of the staggered grid: where the solution lives
[Xc, Yc] = grid2DCurv(k, X, Y);

% Curvilinear mimetic Laplacian with Dirichlet boundary conditions
BC = robinBC2D(k, m, 1, n, 1, 1, 0);
L = lap2DCurv(k, X, Y)+BC;

% Right-hand side: f at the cell centers, the solution on the boundary
RHS = reshape(f(Xc, Yc)', [], 1);
exact = reshape(F(Xc, Yc)', [], 1);
bdry = any(BC, 2);
RHS(bdry) = exact(bdry);

% Solve the system of linear equations
U = reshape(L\RHS, m+2, n+2)';

fprintf('Maximum error: %.2e\n', max(max(abs(U-F(Xc, Yc)))))

% Plot the grid
figure
set(gcf, 'Color', 'w')
mesh(X, Y, zeros(n+1, m+1), 'Marker', '.', 'MarkerSize', 10)
title('Grid')
xlabel('x')
ylabel('y')
view([0 90])
axis equal

% Plot the exact solution, the approximation and the error
figure
set(gcf, 'Color', 'w')
subplot(1, 3, 1)
surf(Xc, Yc, F(Xc, Yc), 'EdgeColor', 'none')
title('Exact')
xlabel('x')
ylabel('y')
view([0 90])
axis equal
colorbar
shading interp
subplot(1, 3, 2)
surf(Xc, Yc, U, 'EdgeColor', 'none')
title(['Approximation, k = ' num2str(k)])
xlabel('x')
ylabel('y')
view([0 90])
axis equal
colorbar
shading interp
subplot(1, 3, 3)
surf(Xc, Yc, U-F(Xc, Yc), 'EdgeColor', 'none')
title('Error')
xlabel('x')
ylabel('y')
view([0 90])
axis equal
colorbar
shading interp
