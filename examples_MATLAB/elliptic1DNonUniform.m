% Solves the 1D Poisson equation with Dirichlet boundary conditions on a
% non-uniform grid, with small cells where the solution has a boundary layer
clc
close all

addpath('../mole_MATLAB')

% Parameters
k = 4;         % Order of accuracy
m = 40;        % Number of cells (at least 2k+1)
delta = 0.02;  % Thickness of the boundary layer at x = 0

% Exact solution and its second derivative
F = @(x) exp(-x/delta);
f = @(x) exp(-x/delta)/delta^2;

% Edges of the cells: a uniform grid on [0, 1] stretched smoothly, so that
% the last cell is exp(a) times as large as the first one
a = 4;
xf = (exp(a*(0 : m)'/m)-1)/(exp(a)-1);

% Cell centers, with the two boundaries: where the solution lives. They are
% the images of the cell centers of the uniform grid, and not the midpoints
% of the edges: with the midpoints the order would be 2 for every k
xc = interpolFacesToCentersG1D(k, m)*xf;

% Non-uniform mimetic Laplacian with Dirichlet boundary conditions (these
% do not depend on the step size, hence the 1)
L = divNonUniform(k, xf)*gradNonUniform(k, xc)+robinBC(k, m, 1, 1, 0);

% Right-hand side: f at the cell centers, the solution on the boundary
RHS = f(xc);
RHS([1 end]) = F(xc([1 end]));

% Solve the system of linear equations
U = L\RHS;

fprintf('Maximum error: %.2e\n', max(abs(U-F(xc))))

% The same problem on a uniform grid with as many cells
dx = 1/m;
xu = [0 dx/2 : dx : 1-dx/2 1]';
RHS = f(xu);
RHS([1 end]) = F(xu([1 end]));
Uu = (lap(k, m, dx)+robinBC(k, m, dx, 1, 0))\RHS;

fprintf('Maximum error on a uniform grid with as many cells: %.2e\n', ...
                                                       max(abs(Uu-F(xu))))

% Plot the exact solution, the approximation and the error
figure
set(gcf, 'Color', 'w')
subplot(1, 2, 1)
x = linspace(0, 1, 1000);
plot(x, F(x), xc, U, 'o')
legend('Exact', ['Approximation, k = ' num2str(k)])
title('Poisson''s equation on a non-uniform grid')
xlabel('x')
ylabel('u(x)')
subplot(1, 2, 2)
semilogy(xc(2:end-1), abs(U(2:end-1)-F(xc(2:end-1))), 'o-', ...
         xu(2:end-1), abs(Uu(2:end-1)-F(xu(2:end-1))), 's-')
legend('Non-uniform grid', 'Uniform grid', 'Location', 'East')
title('Error')
xlabel('x')
ylabel('|U - u(x)|')
