% Tests of the boundary operators of the non-uniform grids
% (robinBCNonUniform, mixedBCNonUniform and their 2D and 3D versions)
%
%   1. On uniform ticks they are robinBC, mixedBC and their 2D and 3D
%      versions
%   2. On any ticks they are exact for linear fields: every side gets its
%      own condition, along its own outward normal, whichever way the ticks
%      run, down to the fewest cells that they take. With the opposite
%      coefficients they are the opposite operators
%   3. Poisson's equation in 1-D with a*u + b*du/dn given at both ends, on
%      increasing ticks and on decreasing ones, and in 2-D with a different
%      condition on each side: the errors are those of a separate
%      implementation
%   4. So are the operators themselves
%   5. On a tensor-product grid they are the curvilinear boundary operators

addpath('../mole_MATLAB')

tol = 1e-10;

% The checks are written as ~(... <= ...), so that a NaN fails them
mx = @(A) full(max(abs(A(:)))+0*sum(A(:)));
% The stretching of test16
stretch = @(s) s+0.1*sin(2*pi*s);
% A condition of each type, with different coefficients on the six sides,
% and the same ones with the two sides of each axis exchanged: every type is
% then met at the first tick and at the last one
c = {'Dirichlet', 2, 'Neumann', 3, 'Robin', [2 3], 'Neumann', 1, ...
     'Neumann', 2, 'Robin', [1 4]};
d = c([3 4 1 2 7 8 5 6 11 12 9 10]);
% The conditions of c with the opposite coefficients, which give the
% opposite operator
opp = c;
opp(2:2:end) = cellfun(@uminus, c(2:2:end), 'UniformOutput', false);

% ---- 1. Uniform ticks ----
for k = [2 4 6 8]
    m = 2*k+1; n = 2*k+2; o = 2*k+3;
    dx = 0.37; dy = 0.21; dz = 0.5;
    xc = [0 dx/2 : dx : m*dx-dx/2 m*dx];
    yc = [0 dy/2 : dy : n*dy-dy/2 n*dy];
    zc = [0 dz/2 : dz : o*dz-dz/2 o*dz];

    Bn = {robinBCNonUniform(k, xc, 2, 3), ...
          robinBC2DNonUniform(k, xc, yc, 2, 3), ...
          robinBC3DNonUniform(k, xc, yc, zc, 2, 3), ...
          mixedBCNonUniform(k, xc, c{1:4}), ...
          mixedBC2DNonUniform(k, xc, yc, c{1:8}), ...
          mixedBC3DNonUniform(k, xc, yc, zc, c{:}), ...
          mixedBCNonUniform(k, xc, d{1:4}), ...
          mixedBC2DNonUniform(k, xc, yc, d{1:8}), ...
          mixedBC3DNonUniform(k, xc, yc, zc, d{:})};
    Bu = {robinBC(k, m, dx, 2, 3), ...
          robinBC2D(k, m, dx, n, dy, 2, 3), ...
          robinBC3D(k, m, dx, n, dy, o, dz, 2, 3), ...
          mixedBC(k, m, dx, c{1:4}), ...
          mixedBC2D(k, m, dx, n, dy, c{1:8}), ...
          mixedBC3D(k, m, dx, n, dy, o, dz, c{:}), ...
          mixedBC(k, m, dx, d{1:4}), ...
          mixedBC2D(k, m, dx, n, dy, d{1:8}), ...
          mixedBC3D(k, m, dx, n, dy, o, dz, d{:})};
    for i = 1 : numel(Bn)
        if ~isequal(size(Bn{i}), size(Bu{i})) || ...
           ~(mx(Bn{i}-Bu{i}) <= 1e-12*mx(Bu{i}))
            fprintf("Test FAILED! (uniform ticks, operator %d, k = %d)\n", i, k);
            return
        end
    end

    % Dirichlet conditions do not depend on the ticks: two entries, and
    % nothing of the gradient
    B = robinBCNonUniform(k, stretch(xc/xc(end)), 1, 0);
    if nnz(B) ~= 2 || ~isequal(B, robinBC(k, m, 1, 1, 0))
        fprintf("Test FAILED! (Dirichlet conditions, k = %d)\n", k);
        return
    end
end

% ---- 2. Linear fields on uneven ticks ----
% The cell centers are the midpoints of the edges. On each side
% a*u + b*du/dn is exact, n being the outward normal, and the other rows are
% empty. Four times. In the first three the 2k cells that the operators take
% at least are along x, then along y, then along z, with one more and two
% more along the axes that follow; and the ticks of y, then of z, then of x
% decrease. In the fourth every axis has the fewest cells, and its ticks
% decrease. The first tick of an axis whose ticks decrease, which takes its
% "left", "bottom" or "front" condition, is its largest coordinate
ux = 2; uy = -3; uz = 0.5;
for k = [2 4 6 8]
    for trial = 1 : 4
        cells = 2*k+[0 1 2; 2 0 1; 1 2 0; 0 0 0];
        m = cells(trial, 1); n = cells(trial, 2); o = cells(trial, 3);
        xf = cumsum([0 0.3+0.2*abs(sin(7.3*(1:m)))]);
        yf = cumsum([-1 0.2+0.1*abs(sin(3.1*(1:n)))]);
        zf = cumsum([0.5 0.1+0.3*abs(sin(5.7*(1:o)))]);
        if any(trial == [3 4])
            xf = fliplr(xf);
        end
        if any(trial == [1 4])
            yf = fliplr(yf);
        end
        if any(trial == [2 4])
            zf = fliplr(zf);
        end
        xc = [xf(1) (xf(1:end-1)+xf(2:end))/2 xf(end)]';
        yc = [yf(1) (yf(1:end-1)+yf(2:end))/2 yf(end)]';
        zc = [zf(1) (zf(1:end-1)+zf(2:end))/2 zf(end)]';
        % The way the ticks of each axis run: the outward normal points
        % along the axis at its last tick if they increase, and at its first
        % one if they decrease
        sx = sign(xc(end)-xc(1));
        sy = sign(yc(end)-yc(1));
        sz = sign(zc(end)-zc(1));

        % 1-D, along each axis: each type at the first tick and at the last
        % one, with these coefficients and with the opposite ones (sg = -1),
        % which give the opposite values. dn is du/dn at the last tick, and
        % -dn at the first one
        ticks = {xc, yc, zc};
        slope = [ux uy uz];
        e = 0;
        for a = 1 : 3
            t = ticks{a};
            U = 1+slope(a)*t;
            dn = slope(a)*sign(t(end)-t(1));
            for sg = [1 -1]
                cR = sg*[2 3]; cN = sg*0.7; cD = sg*5;
                E = zeros(numel(t), 1);
                E(1) = 2*U(1)-3*dn;
                E(end) = 0.7*dn;
                B = mixedBCNonUniform(k, t, 'Robin', cR, 'Neumann', cN);
                e = mx([e; B*U-sg*E]);
                E(end) = 2*U(end)+3*dn;
                B = robinBCNonUniform(k, t, cR(1), cR(2));
                e = mx([e; B*U-sg*E]);
                E(1) = -0.7*dn;
                E(end) = 5*U(end);
                B = mixedBCNonUniform(k, t, 'Neumann', cN, 'Dirichlet', cD);
                e = mx([e; B*U-sg*E]);
                E(1) = 5*U(1);
                E(end) = 2*U(end)+3*dn;
                B = mixedBCNonUniform(k, t, 'Dirichlet', cD, 'Robin', cR);
                e = mx([e; B*U-sg*E]);
            end
        end
        if ~(e <= tol)
            fprintf("Test FAILED! (linear fields, 1-D, k = %d)\n", k);
            return
        end

        % 2-D: the corners belong to the sides of y. With the opposite
        % coefficients, the opposite values
        [X, Y] = ndgrid(xc, yc);
        U = 1+ux*X+uy*Y;
        E = zeros(m+2, n+2);
        E(1, :) = 2*U(1, :);              % Dirichlet 2
        E(end, :) = 3*sx*ux;              % Neumann 3
        E(:, 1) = 2*U(:, 1)-3*sy*uy;      % Robin [2 3], at the first tick of y
        E(:, end) = sy*uy;                % Neumann 1, at the last one
        e = mx([mixedBC2DNonUniform(k, xc, yc, c{1:8})*U(:)-E(:); ...
                mixedBC2DNonUniform(k, xc, yc, opp{1:8})*U(:)+E(:)]);
        E(1, :) = 2*U(1, :)-3*sx*ux;
        E(end, :) = 2*U(end, :)+3*sx*ux;
        E(:, 1) = 2*U(:, 1)-3*sy*uy;
        E(:, end) = 2*U(:, end)+3*sy*uy;
        e = mx([e; robinBC2DNonUniform(k, xc, yc, 2, 3)*U(:)-E(:); ...
                robinBC2DNonUniform(k, xc, yc, -2, -3)*U(:)+E(:)]);
        if ~(e <= tol)
            fprintf("Test FAILED! (linear fields, 2-D, k = %d)\n", k);
            return
        end

        % 3-D: the edges and the corners belong to the sides of z first, and
        % to those of y next
        [X, Y, Z] = ndgrid(xc, yc, zc);
        U = 1+ux*X+uy*Y+uz*Z;
        E = zeros(m+2, n+2, o+2);
        E(1, :, :) = 2*U(1, :, :);
        E(end, :, :) = 3*sx*ux;
        E(:, 1, :) = 2*U(:, 1, :)-3*sy*uy;
        E(:, end, :) = sy*uy;
        E(:, :, 1) = -2*sz*uz;                  % Neumann 2
        E(:, :, end) = U(:, :, end)+4*sz*uz;    % Robin [1 4]
        e = mx([mixedBC3DNonUniform(k, xc, yc, zc, c{:})*U(:)-E(:); ...
                mixedBC3DNonUniform(k, xc, yc, zc, opp{:})*U(:)+E(:)]);
        E(1, :, :) = 2*U(1, :, :)-3*sx*ux;
        E(end, :, :) = 2*U(end, :, :)+3*sx*ux;
        E(:, 1, :) = 2*U(:, 1, :)-3*sy*uy;
        E(:, end, :) = 2*U(:, end, :)+3*sy*uy;
        E(:, :, 1) = 2*U(:, :, 1)-3*sz*uz;
        E(:, :, end) = 2*U(:, :, end)+3*sz*uz;
        e = mx([e; robinBC3DNonUniform(k, xc, yc, zc, 2, 3)*U(:)-E(:); ...
                robinBC3DNonUniform(k, xc, yc, zc, -2, -3)*U(:)+E(:)]);
        if ~(e <= tol)
            fprintf("Test FAILED! (linear fields, 3-D, k = %d)\n", k);
            return
        end
    end
end

% ---- 3. Poisson's equation ----
% In 1-D: u = sin(3x+1) on stretched ticks, with 2u + 3du/dn given at both
% ends. The largest errors for 20 and 40 cells, the two boundaries included,
% are those of a separate implementation. So they are on the same ticks
% taken from x = 1 to x = 0
ref = [7.1604e-3 1.8548e-3; 6.8715e-4 1.3878e-5; ...
       2.4906e-4 2.4765e-6; 7.2260e-5 4.3041e-7];
for k = [2 4 6 8]
    for r = 1 : 2
        m = 20*r;
        for way = 1 : 2
            xf = stretch((0:m)'/m);
            % du/dn is -u' at x = 0 and u' at x = 1
            g = [2*sin(1)-9*cos(1); 2*sin(4)+9*cos(4)];
            if way == 2
                xf = flipud(xf);
                g = flipud(g);
            end
            xc = interpolFacesToCentersG1D(k, m)*xf;
            L = divNonUniform(k, xf)*gradNonUniform(k, xc)+ ...
                robinBCNonUniform(k, xc, 2, 3);
            u = sin(3*xc+1);
            rhs = -9*u;
            rhs([1 end]) = g;
            if ~(abs(mx(L\rhs-u)/ref(k/2, r)-1) <= 0.01)
                fprintf("Test FAILED! (Poisson's equation, 1-D, k = %d)\n", k);
                return
            end
        end
    end
end

% In 2-D: u = sin(2x+1)*exp(y), whose Laplacian is -3u, with the conditions
% of c on the four sides. The largest errors for 16 by 18 and for 32 by 36
% cells, corners included; at k = 8 the divergence needs 17 cells
ref = [1.4939e-2 3.8456e-3; 1.9511e-3 5.7871e-5; ...
       4.4527e-4 7.4538e-6; NaN 1.1197e-6];
for k = [2 4 6 8]
    for r = 1 : 2
        m = 16*r; n = 18*r;
        if m < 2*k+1
            continue
        end
        xf = stretch((0:m)'/m); yf = 1.5*stretch((0:n)'/n);
        xc = interpolFacesToCentersG1D(k, m)*xf;
        yc = interpolFacesToCentersG1D(k, n)*yf;
        L = div2DNonUniform(k, xf, yf)*grad2DNonUniform(k, xc, yc)+ ...
            mixedBC2DNonUniform(k, xc, yc, c{1:8});
        [X, Y] = ndgrid(xc, yc);
        u = sin(2*X+1).*exp(Y);
        ux = 2*cos(2*X+1).*exp(Y);
        rhs = -3*u;
        rhs(1, :) = 2*u(1, :);                 % Left: Dirichlet 2
        rhs(end, :) = 3*ux(end, :);            % Right: Neumann 3
        rhs(:, 1) = 2*u(:, 1)-3*u(:, 1);       % Bottom: Robin [2 3]; du/dy = u
        rhs(:, end) = u(:, end);               % Top: Neumann 1
        if ~(abs(mx(L\rhs(:)-u(:))/ref(k/2, r)-1) <= 0.01)
            fprintf("Test FAILED! (Poisson's equation, 2-D, k = %d)\n", k);
            return
        end
    end
end

% ---- 4. The operators themselves ----
% Each one as the number sqrt(1:rows)*B*sqrt(1:cols)', on stretched ticks
% with 2k+1, 2k+3 and 2k+2 cells along x, y and z: robinBCNonUniform and its
% 2D and 3D versions with a = 2 and b = 3, then mixedBCNonUniform and its
% 2D and 3D versions with the conditions of c. A separate implementation
% gave the same twelve digits
ref = [17.101357271530784, 2014.77012630947, 156493.28336703539, ...
       8.6603964558291437, 168.0235320414414, 89648.837318780134; ...
       25.961800013423883, 7289.8590457179271, 1319442.4035767675, ...
       15.313997449035497, 231.23419234434277, 794270.74733805773; ...
       34.877132833029862, 17930.668706406541, 5846813.1891104393, ...
       22.50513413467263, 47.342559356684433, 3618559.1631709803; ...
       43.831539579692389, 35865.277577350251, 18383120.875808582, ...
       30.084589093292948, -628.22025620757267, 11595391.760460466];
red = @(B) full(sqrt(1:size(B, 1))*B*sqrt(1:size(B, 2))');
for k = [2 4 6 8]
    m = 2*k+1; n = 2*k+3; o = 2*k+2;
    xc = interpolFacesToCentersG1D(k, m)*(0.3+1.7*stretch((0:m)'/m));
    yc = interpolFacesToCentersG1D(k, n)*(-1+0.9*stretch((0:n)'/n));
    zc = interpolFacesToCentersG1D(k, o)*(2*stretch((0:o)'/o));
    val = [red(robinBCNonUniform(k, xc, 2, 3)), ...
           red(robinBC2DNonUniform(k, xc, yc, 2, 3)), ...
           red(robinBC3DNonUniform(k, xc, yc, zc, 2, 3)), ...
           red(mixedBCNonUniform(k, xc, c{1:4})), ...
           red(mixedBC2DNonUniform(k, xc, yc, c{1:8})), ...
           red(mixedBC3DNonUniform(k, xc, yc, zc, c{:}))];
    if ~(mx(val./ref(k/2, :)-1) <= tol)
        fprintf("Test FAILED! (reference numbers, k = %d)\n", k);
        return
    end
end

% ---- 5. On a tensor-product grid they are the curvilinear boundary
%      operators, with as many entries. The cell centers are those of
%      grid2DCurv and grid3DCurv ----
for k = [2 4 6 8]
    m = 2*k+1; n = 2*k+3; o = 2*k+2;
    xf = 0.3+1.7*stretch((0:m)/m);
    yf = -1+0.9*stretch((0:n)/n);
    zf = 2*stretch((0:o)/o);

    [X, Y] = meshgrid(xf, yf);
    [Xc, Yc] = grid2DCurv(k, X, Y);
    B = robinBC2DNonUniform(k, Xc(2, :), Yc(:, 2), 2, 3);
    Bc = robinBC2D(k, m, 1, n, 1, 2, 0)+neumann2DCurv(k, X, Y, 3);
    if nnz(B) ~= nnz(Bc) || ~(mx(B-Bc) <= tol*mx(B))
        fprintf("Test FAILED! (curvilinear operators, 2-D, k = %d)\n", k);
        return
    end

    [X, Y, Z] = meshgrid(xf, yf, zf);
    [Xc, Yc, Zc] = grid3DCurv(k, X, Y, Z);
    B = robinBC3DNonUniform(k, Xc(2, :, 2), Yc(:, 2, 2), ...
                            squeeze(Zc(2, 2, :)), 2, 3);
    Bc = robinBC3D(k, m, 1, n, 1, o, 1, 2, 0)+neumann3DCurv(k, X, Y, Z, 3);
    if nnz(B) ~= nnz(Bc) || ~(mx(B-Bc) <= tol*mx(B))
        fprintf("Test FAILED! (curvilinear operators, 3-D, k = %d)\n", k);
        return
    end
end

fprintf("Test PASSED!\n");
