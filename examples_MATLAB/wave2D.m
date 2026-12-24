% Solves the 2D Wave equation with MDM and position Verlet algorithm

clc
close all

addpath('../mole_MATLAB')

% Spatial discretization
k = 2;   % Order of accuracy
m = 50;  % Number of cells along the x-axis
n = m;   % Number of cells along the y-axis
a = 0;   % West
b = 1;   % East
c = 0;   % South
d = 1;   % North
dx = (b-a)/m;  % Step length along the x-axis
dy = (d-c)/n;  % Step length along the y-axis

% 2D Staggered grid
xgrid = [a a+dx/2 : dx : b-dx/2 b];
ygrid = [c c+dy/2 : dy : d-dy/2 d];

[X, Y] = ndgrid(xgrid, ygrid); % ndgrid, so that x runs fastest

% Mimetic operator (Laplacian). Its boundary rows are empty, so the "force" is
% zero at the boundary and the membrane stays where the initial condition
% puts it there (Dirichlet BC). Use k = 2 or 4: for k = 6 and 8 this Laplacian
% has complex eigenvalues and the solution grows without bound
L = lap2D(k, m, dx, n, dy);

% Wave propagation speed
speed = 1;  % sqrt(T/p), with T/p the tension over the density

% "Force" function
F = @(x, speed) (speed^2)*L*x;

% Simulation time
TIME = 1;

% Temporal discretization based on CFL condition
dt = min(dx, dy)/(2*speed); % dt = h on Young's paper

% Initial condition
ICU = @(x, y) sin(pi.*x).*sin(pi.*y);
uold = ICU(X, Y);
ICV = @(x, y) zeros((m+2)*(n+2), 1); % The velocity lives where the position does
vold = ICV(X, Y);

uold = reshape(uold, (m+2)*(n+2), 1);

theta = 1/(2-2^(1/3)); % From Peter Young's paper

%v = VideoWriter('membrane2D_Corbino.avi', 'Uncompressed AVI');
%v.FrameRate = 20;
%open(v);

% Time loop
for t = 1 : round(TIME/dt) % After t steps the solution is at time t*dt
    % Apply "position Verlet" algorithm -----------------------------------
    uold = uold + 0.5*dt*vold;
    vnew = vold + dt*F(uold, speed);
    unew = uold + 0.5*dt*vnew;
    
    % Update
    uold = unew;
    vold = vnew;
    
    % Plot result
    mesh(X, Y, reshape(unew, m+2, n+2))
    title(['Elastic membrane with position Verlet \newlineTime = ' num2str(dt*t, '%1.2f')])
    xlabel('x')
    ylabel('y')
    zlabel('z')
    colorbar
    caxis([-1, 1])
    axis([0 1 0 1 -1 1])
    drawnow
    
    %M(t+1) = getframe(gcf);
end

%writeVideo(v, M)
%close(v)
