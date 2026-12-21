% Computes the gradient of a scalar field and the divergence of a vector
% field on a wavy grid, using the three-dimensional curvilinear mimetic
% gradient and divergence, and compares them with the exact ones
clc
close all

addpath('../mole_MATLAB')

% Parameters
k = 4;  % Order of accuracy
m = 20; % Number of cells along the xi-axis (at least 2k+1)
n = 20; % Number of cells along the eta-axis (at least 2k+1)
o = 20; % Number of cells along the zeta-axis (at least 2k+1)

% Scalar field, its gradient (the vector field) and the divergence of it
F = @(X, Y, Z) sin(pi*X).*sin(pi*Y).*sin(pi*Z);
Fx = @(X, Y, Z) pi*cos(pi*X).*sin(pi*Y).*sin(pi*Z);
Fy = @(X, Y, Z) pi*sin(pi*X).*cos(pi*Y).*sin(pi*Z);
Fz = @(X, Y, Z) pi*sin(pi*X).*sin(pi*Y).*cos(pi*Z);
divF = @(X, Y, Z) -3*pi^2*sin(pi*X).*sin(pi*Y).*sin(pi*Z);

% Wavy grid on the unit cube: the nodes, one more than cells per axis
[X, Y, Z] = meshgrid(linspace(0, 1, m+1), linspace(0, 1, n+1), linspace(0, 1, o+1));
W = 0.05*sin(2*pi*X).*sin(2*pi*Y).*sin(2*pi*Z);
X = X+W;
Y = Y+W;
Z = Z+W;

% Staggered grid: the centers, where scalar fields live, and the u-, v- and
% w-faces, where the x-, y- and z-component of vector fields live
[Xc, Yc, Zc, Xu, Yu, Zu, Xv, Yv, Zv, Xw, Yw, Zw] = grid3DCurv(k, X, Y, Z);

% Curvilinear mimetic operators
G = grad3DCurv(k, X, Y, Z);
D = div3DCurv(k, X, Y, Z);

% Fields are flattened with xi running fastest
column = @(A) reshape(permute(A, [2 1 3]), [], 1);

% Gradient of the scalar field: its x-component on the u-faces, followed by
% its y-component on the v-faces and its z-component on the w-faces
grad = G*column(F(Xc, Yc, Zc));
nu = (m+1)*n*o;
nv = m*(n+1)*o;
Gx = permute(reshape(grad(1 : nu), m+1, n, o), [2 1 3]);
Gy = permute(reshape(grad(nu+1 : nu+nv), m, n+1, o), [2 1 3]);
Gz = permute(reshape(grad(nu+nv+1 : end), m, n, o+1), [2 1 3]);

% Divergence of the vector field, at the cell centers. As with div3D, the
% rows of the boundary points are empty.
div = D*[column(Fx(Xu, Yu, Zu)); column(Fy(Xv, Yv, Zv)); column(Fz(Xw, Yw, Zw))];
div = permute(reshape(div, m+2, n+2, o+2), [2 1 3]);
div = div(2:end-1, 2:end-1, 2:end-1);
Xd = Xc(2:end-1, 2:end-1, 2:end-1);
Yd = Yc(2:end-1, 2:end-1, 2:end-1);
Zd = Zc(2:end-1, 2:end-1, 2:end-1);

Ex = Gx-Fx(Xu, Yu, Zu);
Ey = Gy-Fy(Xv, Yv, Zv);
Ez = Gz-Fz(Xw, Yw, Zw);
Ed = div-divF(Xd, Yd, Zd);
fprintf('Maximum error of the gradient:   %.2e\n', ...
        max([max(abs(Ex(:))), max(abs(Ey(:))), max(abs(Ez(:)))]))
fprintf('Maximum error of the divergence: %.2e\n', max(abs(Ed(:))))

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

% Plot the exact x-component of the gradient, the approximation and the
% error, and the same for the divergence
figure
set(gcf, 'Color', 'w')
fields = {Fx(Xu, Yu, Zu), Gx, Ex, divF(Xd, Yd, Zd), div, Ed};
names = {'Exact df/dx', ['Approximation, k = ' num2str(k)], 'Error', ...
         'Exact divergence', ['Approximation, k = ' num2str(k)], 'Error'};
for i = 1 : 6
    subplot(2, 3, i)
    if i <= 3
        scatter3(Xu(:), Yu(:), Zu(:), 30, fields{i}(:), 'Filled')
    else
        scatter3(Xd(:), Yd(:), Zd(:), 30, fields{i}(:), 'Filled')
    end
    title(names{i})
    xlabel('x')
    ylabel('y')
    zlabel('z')
    axis equal
    colorbar
end
