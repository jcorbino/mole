% Solves the 2D Poisson equation with Robin boundary conditions on a
% quarter of an annulus, using the curvilinear mimetic Laplacian and the
% curvilinear mimetic Neumann operator
clc
close all

addpath('../mole_MATLAB')

% Parameters
k = 4;  % Order of accuracy
m = 40; % Number of cells along the xi-axis, the radius (at least 2k+1)
n = 40; % Number of cells along the eta-axis, the angle (at least 2k+1)
a = 1;  % Dirichlet coefficient
b = 1;  % Neumann coefficient

% Exact solution, its gradient and its Laplacian
F = @(X, Y) sin(pi*X).*sin(pi*Y);
Fx = @(X, Y) pi*cos(pi*X).*sin(pi*Y);
Fy = @(X, Y) pi*sin(pi*X).*cos(pi*Y);
f = @(X, Y) -2*pi^2*sin(pi*X).*sin(pi*Y);

% Quarter of an annulus: the nodes, one more than cells per axis
[R, T] = meshgrid(linspace(1, 2, m+1), linspace(0, pi/2, n+1));
X = R.*cos(T);
Y = R.*sin(T);

% Centers of the staggered grid: where the solution lives
[Xc, Yc] = grid2DCurv(k, X, Y);

% Curvilinear mimetic Laplacian with the boundary condition
% a*u + b*du/dn = g, n being the outward normal of the boundary
BC = robinBC2D(k, m, 1, n, 1, a, 0)+neumann2DCurv(k, X, Y, b);
L = lap2DCurv(k, X, Y)+BC;

% Outward normal at the boundary points: radial on the two arcs, and
% across the two straight sides. The corners go with the straight sides.
Rc = hypot(Xc, Yc);
Nx = zeros(n+2, m+2);
Ny = zeros(n+2, m+2);
Nx(:, 1) = -Xc(:, 1)./Rc(:, 1);       % Inner arc
Ny(:, 1) = -Yc(:, 1)./Rc(:, 1);
Nx(:, end) = Xc(:, end)./Rc(:, end);  % Outer arc
Ny(:, end) = Yc(:, end)./Rc(:, end);
Nx(1, :) = 0;                         % Side along the x-axis
Ny(1, :) = -1;
Nx(end, :) = -1;                      % Side along the y-axis
Ny(end, :) = 0;

% Right-hand side: f at the cell centers, g on the boundary
RHS = reshape(f(Xc, Yc)', [], 1);
g = a*F(Xc, Yc)+b*(Nx.*Fx(Xc, Yc)+Ny.*Fy(Xc, Yc));
g = reshape(g', [], 1);
bdry = any(BC, 2);
RHS(bdry) = g(bdry);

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
