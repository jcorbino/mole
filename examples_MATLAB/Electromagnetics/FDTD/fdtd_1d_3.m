% 3rd example from Sullivan's book
clear; clc; close all;

KE = 200; % Number of cells

% Fields
ex = zeros(1, KE); % Electric
hy = zeros(1, KE); % Magnetic

% Dielectric slab
kstart  = 100;          % Start of the dielectric medium
epsilon = 4;            % Relative permittivity
cb = 0.5 * ones(1, KE); % Initialize to free space
cb(kstart:KE) = 0.5 / epsilon;

% Pulse parameters
t0     = 40; % Temporal center of the incident pulse
spread = 12; % Width of the pulse

% Number of time steps
NSTEPS = 320;

% Set up figure with subplots
figure('Color','w');
subplot(2,1,1);
hEx = plot(ex, 'b', 'LineWidth', 1.5);
title('Electric field');
ylabel('E_x');
ylim([-2 2]);
xline(kstart, '--k')
grid on;

subplot(2,1,2);
hHy = plot(hy, 'r', 'LineWidth', 1.5);
title('Magnetic field');
xlabel('Cell index');
ylabel('H_y');
ylim([-2 2]);
xline(kstart, '--k')
grid on;

% Boundary memory variables
ex_low_m1  = 0;
ex_low_m2  = 0;
ex_high_m1 = 0;
ex_high_m2 = 0;

% sgtitle needs MATLAB >= R2018b, and Octave does not have it
hasSgtitle = exist('sgtitle', 'file');

% Time loop
for n = 1:NSTEPS
    % Update Ex
    ex(2:KE) = ex(2:KE) + cb(2:KE) .* (hy(1:KE-1) - hy(2:KE));

    % Gaussian pulse at the low end
    ex(5) = ex(5) + exp(-0.5 * ((t0 - n) / spread)^2); % Soft

    % Absorbing boundary conditions
    % Left
    ex(1) = ex_low_m2;
    ex_low_m2 = ex_low_m1;
    ex_low_m1 = ex(2);
    % Right
    ex(KE) = ex_high_m2;
    ex_high_m2 = ex_high_m1;
    ex_high_m1 = ex(KE-1);

    % Update Hy
    hy(1:KE-1) = hy(1:KE-1) + 0.5 * (ex(1:KE-1) - ex(2:KE));

    % Update plots
    set(hEx, 'YData', ex);
    set(hHy, 'YData', hy);
    if hasSgtitle
        sgtitle(sprintf('1D FDTD, Gaussian pulse, striking dielectric, ABC, step %.0f', n));
    end
    drawnow;
end
