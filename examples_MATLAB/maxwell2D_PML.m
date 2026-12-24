% 2D TMz Maxwell Solver with Mimetic Operators + split-field PML (Gaussian pulse)
%
% A Gaussian pulse in E_z radiates from the centre of the unit square and is
% absorbed by a perfectly matched layer (Berenger's split-field PML).
%
% Unknowns, in normalized units (c = 1), flattened with x running fastest:
%   E : E_z at the cell centres and boundary nodes, (mx+2)*(my+2) values
%   B : the rotated magnetic field (-B_y, B_x), i.e. -B_y on the vertical
%       edges followed by B_x on the horizontal edges, so that Maxwell's
%       equations read
%           dB/dt = -grad(E_z),    dE_z/dt = -div(B)
%
% In the layer E_z is split as E_z = Ezx + Ezy, and every unknown is damped
% only by the conductivity that acts along its own direction:
%   sigma_x(x) damps Ezx and the vertical-edge block of B,
%   sigma_y(y) damps Ezy and the horizontal-edge block of B.
% Damping all of them by sigma_x + sigma_y instead gives a lossy layer that is
% matched at normal incidence only, and reflects several orders of magnitude
% more.
clear; clc; close all;
addpath("../mole_MATLAB");

mx = 100; my = 100;   % Number of cells
dx = 1/mx; dy = 1/my; % Grid spacing
dt = 0.5*min(dx,dy);  % Time step
steps = 140;

% Mimetic operators
k = 2;
G = dt*grad2D(k, mx, dx, my, dy);
D = dt*div2D(k, mx, dx, my, dy);
N  = (mx+1)*my;       % Number of vertical edges
Dx = D(:, 1:N);       % x- and y-parts of D
Dy = D(:, N+1:end);

% Staggered grid: centers (plus boundary nodes) and edges
xc = [0 dx/2:dx:1-dx/2 1];  xf = 0:dx:1;
yc = [0 dy/2:dy:1-dy/2 1];  yf = 0:dy:1;

% Gaussian initial condition (x runs fastest)
[X, Y] = ndgrid(xc, yc);
E = exp(-400*((X-0.5).^2 + (Y-0.5).^2));
E = E(:);
B = zeros(size(G,1), 1);  % Rotated field (-By; Bx)

% PML profile (polynomial grading), zero in the interior.
% s is a coordinate and L the layer thickness, so the profile is evaluated at
% the actual position of each unknown: a half-cell offset between the samples
% used for E and for B is enough to spoil the absorption.
pml = 30;  sigma_max = 100;  p = 4;
sigma = @(s,L) sigma_max*(max(max(L-s, s-1+L), 0)/L).^p;
ax = @(x) exp(-sigma(x(:), pml*dx)*dt);  % Damping along x
ay = @(y) exp(-sigma(y(:), pml*dy)*dt);  % Damping along y

% Damping vectors at the location of each unknown
aEx = kron(ones(my+2,1), ax(xc));
aEy = kron(ay(yc), ones(mx+2,1));
aB  = [kron(ones(my,1), ax(xf)); kron(ay(yf), ones(mx,1))];

% Split field: Ez = Ezx + Ezy
Ezx = E/2;  Ezy = E/2;

% Leapfrog half-step: B goes from t = 0 to t = dt/2, so the loop below has to
% update E first
B = B - 0.5*G*E;

% Plot (surf wants rows = y, hence the transpose)
fig = figure('Color','w');
if isprop(fig,'Theme'), theme(fig,'light'); end  % R2025a+: keep the axes light on a dark desktop
hSurf = surf(xc, yc, reshape(E, mx+2, my+2).');
shading interp; colormap(hot);
lighting gouraud; material shiny; camlight('headlight');

xlabel x; ylabel y; zlabel('E_z');
zlim([-1 1]); clim([-1 1]);
titleHandle = title('Gaussian pulse with split-field PML. Step: 0');

% Time loop
for n = 1:steps
    % Update fields
    Ezx = aEx.*(Ezx - Dx*B(1:N));
    Ezy = aEy.*(Ezy - Dy*B(N+1:end));
    E   = Ezx + Ezy;
    B   = aB.*(B - G*E);

    % Update plot
    set(hSurf, 'ZData', reshape(E, mx+2, my+2).');
    set(titleHandle, 'String', ['Gaussian pulse with split-field PML. Step: ' num2str(n)]);
    drawnow;
    pause(0.01);
end
