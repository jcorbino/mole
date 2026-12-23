% Accuracy test for the mixed boundary conditions operators (mixedBC,
% mixedBC2D): Poisson's equation with a different condition on each side
%
%   Dirichlet :  a*u            = g
%   Neumann   :  b*du/dn        = g
%   Robin     :  a*u + b*du/dn  = g
%
% with n the outward normal. In 2D the corners belong to the bottom and top
% sides.

addpath('../mole_MATLAB')

% The checks are written as ~(... >= ...), so that a NaN fails them

for k = [2 4 6]
    % ---- 1D: u = exp(x) on [0, 1], Dirichlet on the left, Robin on the right
    err = zeros(1, 2);
    % At order 6 the error on a finer pair of grids is down at the roundoff
    % of the solve, where the rate measured depends on the solver
    if k < 6
        ms = [20 40];
    else
        ms = [13 26];
    end
    for r = 1 : 2
        m = ms(r);
        dx = 1/m;
        x = [0 dx/2 : dx : 1-dx/2 1]';

        A = lap(k, m, dx) + mixedBC(k, m, dx, 'Dirichlet', 1.5, 'Robin', [2 3]);

        rhs = exp(x);
        rhs(1) = 1.5;               % 1.5*u(0)
        rhs(end) = 2*exp(1)+3*exp(1); % 2*u(1) + 3*u'(1)

        err(r) = norm(A\rhs-exp(x), inf);
    end
    if ~(log2(err(1)/err(2)) >= k-0.5)
        fprintf("Test FAILED! (1-D, k = %d)\n", k);
        return
    end

    % ---- 2D: u = exp(x/2)*sin(1.2*y+0.3) on the unit square, whose Laplacian
    % is -1.19*u. Dirichlet on the left, Neumann on the right, Robin on the
    % bottom and Neumann on the top.
    err = zeros(1, 2);
    for r = 1 : 2
        m = ms(r); n = ms(r)+2;
        dx = 1/m; dy = 1/n;
        [X, Y] = ndgrid([0 dx/2 : dx : 1-dx/2 1], [0 dy/2 : dy : 1-dy/2 1]);
        u = exp(X/2).*sin(1.2*Y+0.3);
        ux = u/2;
        uy = 1.2*exp(X/2).*cos(1.2*Y+0.3);

        A = lap2D(k, m, dx, n, dy) + ...
            mixedBC2D(k, m, dx, n, dy, 'Dirichlet', 1.3, 'Neumann', 0.7, ...
                      'Robin', [1.1 0.6], 'Neumann', 0.9);

        rhs = -1.19*u;
        rhs(1, :) = 1.3*u(1, :);                     % Left
        rhs(end, :) = 0.7*ux(end, :);                % Right
        rhs(:, 1) = 1.1*u(:, 1)-0.6*uy(:, 1);        % Bottom, with its corners
        rhs(:, end) = 0.9*uy(:, end);                % Top, with its corners

        err(r) = norm(A\rhs(:)-u(:), inf);
    end
    % With Neumann sides the max-norm order of the default Laplacian, k-1,
    % shows through
    if ~(log2(err(1)/err(2)) >= k-1)
        fprintf("Test FAILED! (2-D, k = %d)\n", k);
        return
    end
end

fprintf("Test PASSED!\n");
