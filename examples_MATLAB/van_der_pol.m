% Solves a second order ODE using our implementation of RK4 (mole_MATLAB/rk4.m)

addpath('../mole_MATLAB')

% van der Pol's equation with mu = 1, as a first-order system
vdp1 = @(t, y) [y(2); (1-y(1)^2)*y(2)-y(1)];

%             func  tspan  dt    y0
[t, y] = rk4(vdp1, [0 20], .1, [2 0]);

plot(t, y(1, :), '-o', t, y(2, :), '-*')
title('Solution of van der Pol''s Equation');
xlabel('t');
ylabel('y');
legend('y_1', 'y_2', 'Location', 'NorthWest')
