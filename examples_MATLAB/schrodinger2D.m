% 2D Time-dependent Schrödinger's equation solved with Mimetic Methods
%
% i dpsi/dt = H psi with H = -1/2 Laplacian (hbar = mass = 1), for a particle
% in a box. With psi = R + i S this is dR/dt = H S, dS/dt = -H R, which the
% position Verlet algorithm advances (R is the "position", S the "momentum").
% The initial state is an eigenstate of the box, so the exact solution is
% psi(x, y, 0) exp(-i E t): the probability density does not change, and the
% real part, which is plotted, oscillates with period 2 pi/E.
clc
close all

addpath('../mole_MATLAB')

% Parameters
Lxy = 1;              % Length of box in x and y
k = 2;                % Order of accuracy (2 or 4, see the Hamiltonian below)
m = 50;               % Number of cells in x
n = 50;               % Number of cells in y
nx = 2;               % Energy level in x
ny = 2;               % Energy level in y
kx = @(nx) nx*pi/Lxy; % Wave vector in x
ky = @(ny) ny*pi/Lxy; % Wave vector in y
dx = Lxy/m;           % Step in x
dy = Lxy/n;           % Step in y
E = (kx(nx)^2+ky(ny)^2)/2; % Energy of the state
dt = 0.5/(1/dx^2+1/dy^2);  % Time step. The scheme needs dt*max(eig(H)) < 2
periods = 2;               % Simulated time, in periods 2 pi/E of the state

% 2D Staggered grid
xgrid = [0 dx/2:dx:Lxy-dx/2 Lxy]; % Staggered grid x
ygrid = [0 dy/2:dy:Lxy-dy/2 Lxy]; % Staggered grid y

[X, Y] = ndgrid(xgrid, ygrid);    % Grid. ndgrid, so that x runs fastest

% Hamiltonian. The boundary rows of the mimetic Laplacian are empty, so psi
% stays zero on the walls of the box. Use k = 2 or 4: for k = 6 and 8 this
% Laplacian has complex eigenvalues and the solution grows without bound
L = lap2D(k, m, dx, n, dy);
H = @(x) -0.5*L*x;

% Initialization
A = 2/Lxy;
psi0 = A*sin(kx(nx)*X).*sin(ky(ny)*Y);
psi0 = psi0(:);
R = psi0;             % Real part of psi
S = zeros(size(R));   % Imaginary part of psi

steps = round(periods*2*pi/E/dt);
every = ceil(steps/100); % Plot about a hundred frames

for i = 1 : steps % After i steps the solution is at time i*dt
    % Position Verlet algorithm
    R = R + 0.5*dt*H(S);
    S = S - dt*H(R);
    R = R + 0.5*dt*H(S);

    % Plotting
    if mod(i, every) == 0 || i == steps
        surf(X, Y, reshape(R, m+2, n+2))
        xlabel('x')
        ylabel('y')
        zlabel('Re(\psi)')
        zlim([-A A]);
        title(['n_x = ',num2str(nx),', n_y = ',num2str(ny),', t = ',num2str(i*dt, '%.4f')]);
        drawnow
    end
end

fprintf('Maximum error at t = %.4f: %.2e\n', steps*dt, ...
        max(abs(R+1i*S-psi0*exp(-1i*E*steps*dt))));
