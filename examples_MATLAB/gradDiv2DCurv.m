% Computes the gradient of a scalar field and the divergence of a vector
% field on a wavy grid, using the curvilinear mimetic gradient and
% divergence, and compares them with the exact ones
clc
close all

addpath('../mole_MATLAB')

% Parameters
k = 4;  % Order of accuracy
m = 40; % Number of cells along the xi-axis (at least 2k+1)
n = 40; % Number of cells along the eta-axis (at least 2k+1)

% Scalar field, its gradient (the vector field) and the divergence of it
F = @(X, Y) sin(pi*X).*sin(pi*Y);
Fx = @(X, Y) pi*cos(pi*X).*sin(pi*Y);
Fy = @(X, Y) pi*sin(pi*X).*cos(pi*Y);
divF = @(X, Y) -2*pi^2*sin(pi*X).*sin(pi*Y);

% Wavy grid on the unit square: the nodes, one more than cells per axis
[X, Y] = meshgrid(linspace(0, 1, m+1), linspace(0, 1, n+1));
W = 0.06*sin(2*pi*X).*sin(2*pi*Y);
X = X+W;
Y = Y+W;

% Staggered grid: the centers, where scalar fields live, and the u- and
% v-faces, where the x- and the y-component of vector fields live
[Xc, Yc, Xu, Yu, Xv, Yv] = grid2DCurv(k, X, Y);

% Curvilinear mimetic operators
G = grad2DCurv(k, X, Y);
D = div2DCurv(k, X, Y);

% Gradient of the scalar field: its x-component on the u-faces, followed by
% its y-component on the v-faces. Fields are flattened with xi running
% fastest.
grad = G*reshape(F(Xc, Yc)', [], 1);
Gx = reshape(grad(1 : (m+1)*n), m+1, n)';
Gy = reshape(grad((m+1)*n+1 : end), m, n+1)';

% Divergence of the vector field, at the cell centers. As with div2D, the
% rows of the boundary points are empty.
div = D*[reshape(Fx(Xu, Yu)', [], 1); reshape(Fy(Xv, Yv)', [], 1)];
div = reshape(div, m+2, n+2)';
div = div(2:end-1, 2:end-1);
Xd = Xc(2:end-1, 2:end-1);
Yd = Yc(2:end-1, 2:end-1);

fprintf('Maximum error of the gradient:   %.2e\n', ...
        max(max(max(abs(Gx-Fx(Xu, Yu)))), max(max(abs(Gy-Fy(Xv, Yv))))))
fprintf('Maximum error of the divergence: %.2e\n', ...
        max(max(abs(div-divF(Xd, Yd)))))

% Plot the grid
figure
set(gcf, 'Color', 'w')
mesh(X, Y, zeros(n+1, m+1), 'Marker', '.', 'MarkerSize', 10)
title('Grid')
xlabel('x')
ylabel('y')
view([0 90])
axis equal

% Plot the exact x-component of the gradient, the approximation and the
% error, and the same for the divergence
figure
set(gcf, 'Color', 'w')
fields = {Fx(Xu, Yu), Gx, Gx-Fx(Xu, Yu), divF(Xd, Yd), div, div-divF(Xd, Yd)};
names = {'Exact df/dx', ['Approximation, k = ' num2str(k)], 'Error', ...
         'Exact divergence', ['Approximation, k = ' num2str(k)], 'Error'};
for i = 1 : 6
    subplot(2, 3, i)
    if i <= 3
        surf(Xu, Yu, fields{i}, 'EdgeColor', 'none')
    else
        surf(Xd, Yd, fields{i}, 'EdgeColor', 'none')
    end
    title(names{i})
    xlabel('x')
    ylabel('y')
    view([0 90])
    axis equal
    colorbar
    shading interp
end
