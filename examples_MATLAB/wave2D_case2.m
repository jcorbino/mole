% Solves 2D Wave Eqn. with MDM and position Verlet algorithm

clc
close all

addpath('../mole_MATLAB')

% Spatial discretization
k = 4;    % Order of accuracy
m = 101;  % Spatial resolution
n = m;    % Spatial resolution
a = -5;   % West
b = 10;   % East
c = -5;   % South
d = 10;   % North
dx = (b-a)/m;
dy = (d-c)/n;

% 2D Staggered grid
xgrid = [a a+dx/2 : dx : b-dx/2 b];
ygrid = [c c+dy/2 : dy : d-dy/2 d];

[X, Y] = ndgrid(xgrid, ygrid); % ndgrid, so that x runs fastest

% Mimetic Operator (Laplacian). Its boundary rows are empty, so the "force" is
% zero at the boundary and the membrane stays where the initial condition
% puts it there (Dirichlet BC). Use k = 2 or 4: for k = 6 and 8 this Laplacian
% has complex eigenvalues and the solution grows without bound
L = lap2D(k, m, dx, n, dy);

% Wave propagation speed
speed = 100;

% "Force" function
F = @(x, speed) (speed^2)*L*x;

% Simulation time
TIME = 0.3;

% Temporal discretization based on CFL condition
dt = min(dx, dy)/(2*speed); % dt = h on Young's paper

% Initial condition
ICU = @(x, y) sin(pi*x).*sin(pi*y).*(x>2).*(x<3).*(y>2).*(y<3);
uold = ICU(X, Y);
ICV = @(x, y) zeros((m+2)*(n+2), 1); % The velocity lives where the position does
vold = ICV(X, Y);

uold = reshape(uold, (m+2)*(n+2), 1);

theta = 1/(2-2^(1/3)); % From Peter Young's paper

%v = VideoWriter('2DWave_Corbino.avi', 'Uncompressed AVI');
%v.FrameRate = 10;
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
    
    % Plot results
    surf(X, Y, reshape(unew, m+2, n+2), 'EdgeColor', 'none')
    title(['2D Wave equation solved with MOLE' '\newlineTime = ' num2str(dt*t, '%1.2f')])
    
    colormap winter
    colorbar

    axis([a b c d -1 1])
    set(gcf, 'color', 'w')
    xlabel('x')
    ylabel('y')
    zlabel('z')
    shading interp
    drawnow
    
    %M(t+1) = getframe(gcf);
end

%writeVideo(v, M)
%close(v)
