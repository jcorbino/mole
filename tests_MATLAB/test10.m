% Order-of-accuracy test for the divergence, the gradient and the periodic
% Laplacian
%
% Each operator is applied to a smooth field sampled on the staggered grid it
% expects, and compared against the analytic derivative. Refining the grid by
% two must drop the error by about 2^k.
%
% The default operators are checked on their interior rows: the boundary rows
% of a 1D divergence are empty by construction, since a BC operator is meant to
% fill them. The periodic operators are checked everywhere, having no such rows.
%
% A convergence rate is a blunt instrument for the boundary closures: on a field
% whose truncation error is large, a closure coefficient wrong in the 11th digit
% changes nothing measurable. So the closures are checked separately, by
% polynomial exactness -- a k-th order operator must differentiate every
% polynomial up to degree k exactly, with no truncation error to hide behind.

addpath('../mole_MATLAB')

% The checks are written as ~(... >= ...) or ~(... <= ...), so that a NaN
% fails them. The observed rate must reach 90% of the nominal order.

% ---- Default operators: d/dx exp(x) on [0, 1] ----
% Grid pairs chosen so the fine error stays well above roundoff. At k = 8 the
% default operators are at roundoff on the coarsest grid they allow, so their
% closures are checked by polynomial exactness below instead.
for k = [2 4 6]
    ms = [40 20 16];
    m = ms(k/2);
    err = zeros(2, 2);
    for r = 1 : 2
        dx = 1/m;
        xc = [0 dx/2 : dx : 1-dx/2 1]';
        xf = (0 : dx : 1)';
        d = div(k, m, dx)*exp(xf);
        err(1, r) = norm(d(2:end-1)-exp(xc(2:end-1)), inf);
        err(2, r) = norm(grad(k, m, dx)*exp(xc)-exp(xf), inf);
        m = 2*m;
    end
    if ~all(log2(err(:, 1)./err(:, 2)) >= 0.9*k)
        fprintf("Test FAILED! (default operators, k = %d)\n", k);
        return
    end
end

% ---- Periodic operators: d/dx sin(x) on [0, 2*pi], every row ----
for k = [2 4 6 8]
    m = 24+8*(k > 4);
    err = zeros(2, 2);
    for r = 1 : 2
        dx = 2*pi/m;
        xc = [0 dx/2 : dx : 2*pi-dx/2 2*pi]';
        xf = (0 : m)'*dx;
        err(1, r) = norm(div(k, m, dx, 'periodic')*sin(xf)-cos(xc), inf);
        % The boundary entries of a periodic scalar are never read
        f = sin(xc); f([1 end]) = 0;
        err(2, r) = norm(grad(k, m, dx, 'periodic')*f-cos(xf), inf);
        m = 2*m;
    end
    if ~all(log2(err(:, 1)./err(:, 2)) >= 0.9*k)
        fprintf("Test FAILED! (periodic operators, k = %d)\n", k);
        return
    end
end

% ---- Periodic Laplacian, on [0, 2*pi] along each axis, every row ----
% Every row of it is a Laplacian, the ones of the boundary nodes included.
% Neither the fields nor their Laplacians vanish at the seams, and the
% boundary entries of the fields, which a periodic operator never reads,
% hold a 7 instead of the field
for k = [2 4 6 8]
    m = 24+8*(k > 4);
    err = zeros(2, 2);
    for r = 1 : 2
        n = m+2;
        dx = 2*pi/m; dy = 2*pi/n;
        xc = [0 dx/2 : dx : 2*pi-dx/2 2*pi]';
        yc = [0 dy/2 : dy : 2*pi-dy/2 2*pi]';

        % 1D: cos(x)
        f = cos(xc); f([1 end]) = 7;
        err(1, r) = norm(lap(k, m, dx, 'periodic')*f+cos(xc), inf);

        % 2D: cos(x+0.3)*sin(y-0.4)
        [X, Y] = ndgrid(xc, yc);
        F = cos(X+0.3).*sin(Y-0.4);
        f = F; f([1 end], :) = 7; f(:, [1 end]) = 7;
        err(2, r) = norm(lap2D(k, m, dx, n, dy, 'periodic')*f(:)+2*F(:), inf);
        m = 2*m;
    end
    if ~all(log2(err(:, 1)./err(:, 2)) >= 0.9*k)
        fprintf("Test FAILED! (periodic Laplacian, k = %d)\n", k);
        return
    end
end

% 3D: cos(x+0.3)*sin(y-0.4)*cos(z+0.7)
for k = [2 4]
    m = 20-2*k;
    err = zeros(1, 2);
    for r = 1 : 2
        n = m+1; o = m+2;
        dx = 2*pi/m; dy = 2*pi/n; dz = 2*pi/o;
        xc = [0 dx/2 : dx : 2*pi-dx/2 2*pi]';
        yc = [0 dy/2 : dy : 2*pi-dy/2 2*pi]';
        zc = [0 dz/2 : dz : 2*pi-dz/2 2*pi]';
        [X, Y, Z] = ndgrid(xc, yc, zc);
        F = cos(X+0.3).*sin(Y-0.4).*cos(Z+0.7);
        f = F; f([1 end], :, :) = 7; f(:, [1 end], :) = 7; f(:, :, [1 end]) = 7;
        L = lap3D(k, m, dx, n, dy, o, dz, 'periodic');
        err(r) = norm(L*f(:)+3*F(:), inf);
        m = 2*m;
    end
    if ~(log2(err(1)/err(2)) >= 0.9*k)
        fprintf("Test FAILED! (periodic Laplacian, 3-D, k = %d)\n", k);
        return
    end
end

% ---- One periodic axis and one that is not ----
% exp(2y)*cos(x+0.3), periodic along x on [0, 2*pi] and not along y on
% [0, 1], and the same with the two axes exchanged. The rows of the
% boundaries that are not periodic are empty, and those next to them lose an
% order, as in the default Laplacian
for k = [2 4 6 8]
    m = 24+8*(k > 4);
    err = zeros(2, 2);
    for r = 1 : 2
        dx = 2*pi/m; dy = 1/m;
        xc = [0 dx/2 : dx : 2*pi-dx/2 2*pi]';
        yc = [0 dy/2 : dy : 1-dy/2 1]';
        [X, Y] = ndgrid(xc, yc);
        F = exp(2*Y).*cos(X+0.3);

        f = F; f([1 end], :) = 7;
        e = lap2D(k, m, dx, m, dy, {'periodic', 'none'})*f(:)-3*F(:);
        e = reshape(e, m+2, m+2);
        err(1, r) = norm(reshape(e(:, 2:end-1), [], 1), inf);

        Ft = F';
        f = Ft; f(:, [1 end]) = 7;
        e = lap2D(k, m, dy, m, dx, {'none', 'periodic'})*f(:)-3*Ft(:);
        e = reshape(e, m+2, m+2);
        err(2, r) = norm(reshape(e(2:end-1, :), [], 1), inf);
        m = 2*m;
    end
    if ~all(log2(err(:, 1)./err(:, 2)) >= 0.9*(k-1))
        fprintf("Test FAILED! (Laplacian with one periodic axis, k = %d)\n", k);
        return
    end
end

% ---- Polynomial exactness of the boundary closures, at every order ----
% This is what catches a closure coefficient that is merely close.
for k = [2 4 6 8]
    m = 2*k+4;
    dx = 1/m;
    xc = [0 dx/2 : dx : 1-dx/2 1]';
    xf = (0 : m)'*dx;

    G = grad(k, m, dx);
    D = div(k, m, dx);
    % robinBC with (a, b) = (0, 1) is pure Neumann, so its two boundary rows
    % must return the OUTWARD normal derivative: -f'(west) and +f'(east)
    BC = robinBC(k, m, dx, 0, 1);
    % The curl of (Fx, Fy) = (y^p, x^p) is p*x^(p-1) - p*y^(p-1), at the nodes
    C = curl2DMatrix(k, m, dx, m, dx);
    [Xn, Yn] = ndgrid(xf, xf);
    [~, Yfx] = ndgrid(xf, xc);   % Fx lives on (m+1) x (m+2) points
    [Xfy, ~] = ndgrid(xc, xf);   % Fy lives on (m+2) x (m+1) points

    % Every error is kept, and not just the largest so far: max skips a NaN
    worst = zeros(4, k+1);
    for p = 0 : k
        dp = @(x) p*x.^max(p-1, 0)*(p > 0);   % Derivative of x^p

        worst(1, p+1) = norm(G*xc.^p-dp(xf), inf);

        % The boundary rows of a default divergence are empty by construction
        d = D*xf.^p;
        worst(2, p+1) = norm(d(2:end-1)-dp(xc(2:end-1)), inf);

        r = BC*xc.^p;
        worst(3, p+1) = norm([r(1)+dp(0), r(end)-dp(1)], inf);

        c = C*[Yfx(:).^p; Xfy(:).^p];
        worst(4, p+1) = norm(c-(dp(Xn(:))-dp(Yn(:))), inf);
    end
    if ~all(worst(:) <= 1e-12)
        fprintf("Test FAILED! (polynomial exactness, k = %d)\n", k);
        return
    end
end

fprintf("Test PASSED!\n");
