% Conservation test for the PERIODIC operators
%
% Summing a divergence over the interior cells must telescope to zero around
% the seam, so the total is conserved for any field. Equivalently, the interior
% column sums of the composite operators vanish:
%
%   sum_interior (D * G)              = 0   (diffusion conserves)
%   sum_interior (D * diag(v) * I)    = 0   (advection conserves)
%
% The advective flux must itself be periodic: faces 1 and m+1 are the same
% physical face, so the velocity has to agree there. Sampling any periodic
% function on the faces gives that for free; an arbitrary vector does not, and
% then nothing is conserved -- correctly so.

addpath('../mole_MATLAB')

tol = 1e-10;

% The checks are written as ~(... <= tol), so that a NaN fails them

% ---- 1D ----
for k = [2 4 6 8]
    m = 30;
    dx = 2*pi/m;

    D = div(k, m, dx, 'periodic');
    G = grad(k, m, dx, 'periodic');
    I = interpol(m, 0.5, 'periodic');

    % A periodic velocity, so v(1) == v(m+1) as the seam requires
    v = 2+cos((0:m)'*dx);
    V = spdiags(v, 0, m+1, m+1);

    diffusion = D*G;
    advection = D*V*I;

    if ~(norm(full(sum(diffusion(2:m+1, :), 1)), inf) <= tol) || ...
       ~(norm(full(sum(advection(2:m+1, :), 1)), inf) <= tol)
        fprintf("Test FAILED! (1-D, k = %d)\n", k);
        return
    end
end

% ---- 2D: the same statement over the interior cells of the grid ----
for k = [2 4]
    m = 12; n = 14;
    dx = 2*pi/m; dy = 2*pi/n;

    D = div2D(k, m, dx, n, dy, 'periodic');
    G = grad2D(k, m, dx, n, dy, 'periodic');
    I = interpol2D(m, n, 0.5, 0.5, 'periodic');

    % Taylor-Green: divergence free, and periodic on the faces it lives on.
    % ndgrid, so that x runs fastest.
    [Xu, Yu] = ndgrid((0:m)*dx, ((1:n)-0.5)*dy);
    [Xv, Yv] = ndgrid(((1:m)-0.5)*dx, (0:n)*dy);
    vel = [reshape(sin(Xu).*cos(Yu), [], 1); reshape(-cos(Xv).*sin(Yv), [], 1)];
    V = spdiags(vel, 0, numel(vel), numel(vel));

    diffusion = D*G;
    advection = D*V*I;

    % Interior cells of the (m+2) x (n+2) layout
    interior = false(m+2, n+2);
    interior(2:end-1, 2:end-1) = true;

    if ~(norm(full(sum(diffusion(interior(:), :), 1)), inf) <= tol) || ...
       ~(norm(full(sum(advection(interior(:), :), 1)), inf) <= tol)
        fprintf("Test FAILED! (2-D, k = %d)\n", k);
        return
    end
end

fprintf("Test PASSED!\n");
