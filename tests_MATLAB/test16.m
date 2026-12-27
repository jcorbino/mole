% Tests for the non-uniform operators (divNonUniform, gradNonUniform and their
% 2D and 3D counterparts)
%
%   1. On uniform ticks they are the uniform operators
%   2. On any ticks they are exact for linear fields
%   3. On smoothly stretched ticks they converge with order k
%   4. So they do with the cell centers interpolated from the edges, and so
%      does the Poisson problem built on them, in 1-D and in 2-D

addpath('../mole_MATLAB')

tol = 1e-9;

% The checks are written as ~(... <= ...), so that a NaN fails them
mx = @(A) full(max(abs(A(:)))+0*sum(A(:)));

for k = [2 4 6 8]
    % ---- Uniform ticks ----
    m = 2*k+1; n = 2*k+2; o = 2*k+3;
    dx = 0.37; dy = 0.21; dz = 0.5;
    xf = (0:m)*dx; yf = (0:n)*dy; zf = (0:o)*dz;
    xc = [0 dx/2 : dx : m*dx-dx/2 m*dx];
    yc = [0 dy/2 : dy : n*dy-dy/2 n*dy];
    zc = [0 dz/2 : dz : o*dz-dz/2 o*dz];

    % The boundary rows of the divergence are empty, so only compare the rest
    D = divNonUniform(k, xf); Dc = div(k, m, dx);
    G = gradNonUniform(k, xc); Gc = grad(k, m, dx);
    if ~(mx(D(2:end-1, :)-Dc(2:end-1, :)) <= tol*mx(Dc)) || ~(mx(G-Gc) <= tol*mx(Gc))
        fprintf("Test FAILED! (uniform ticks, 1-D, k = %d)\n", k);
        return
    end

    D = div2DNonUniform(k, xf, yf); Dc = div2D(k, m, dx, n, dy);
    G = grad2DNonUniform(k, xc, yc); Gc = grad2D(k, m, dx, n, dy);
    if ~isequal(size(D), size(Dc)) || ~isequal(size(G), size(Gc)) || ...
       ~(mx(D-Dc) <= tol*mx(Dc)) || ~(mx(G-Gc) <= tol*mx(Gc))
        fprintf("Test FAILED! (uniform ticks, 2-D, k = %d)\n", k);
        return
    end

    if k <= 4
        D = div3DNonUniform(k, xf, yf, zf); Dc = div3D(k, m, dx, n, dy, o, dz);
        G = grad3DNonUniform(k, xc, yc, zc); Gc = grad3D(k, m, dx, n, dy, o, dz);
        if ~isequal(size(D), size(Dc)) || ~isequal(size(G), size(Gc)) || ...
           ~(mx(D-Dc) <= tol*mx(Dc)) || ~(mx(G-Gc) <= tol*mx(Gc))
            fprintf("Test FAILED! (uniform ticks, 3-D, k = %d)\n", k);
            return
        end
    end

    % ---- Linear fields on uneven ticks ----
    xf = cumsum([0 0.3+0.2*abs(sin(7.3*(1:m)))]);
    xc = [xf(1) (xf(1:end-1)+xf(2:end))/2 xf(end)];
    d = divNonUniform(k, xf)*(2+3*xf');
    g = gradNonUniform(k, xc)*(2+3*xc');
    if ~(mx(d(2:end-1)-3) <= tol) || ~(mx(g-3) <= tol)
        fprintf("Test FAILED! (linear fields, k = %d)\n", k);
        return
    end
end

% ---- Order of accuracy on smoothly stretched ticks ----
for k = [2 4 6]
    err = zeros(2, 2);
    ms = [40 80];
    stretch = @(s) s+0.1*sin(2*pi*s);
    for r = 1 : 2
        m = ms(r);
        xf = stretch((0:m)/m)';
        xc = stretch([0 ((1:m)-0.5)/m 1])';
        d = divNonUniform(k, xf)*exp(xf);
        err(1, r) = mx(d(2:end-1)-exp(xc(2:end-1)));
        err(2, r) = mx(gradNonUniform(k, xc)*exp(xc)-exp(xf));
    end
    if ~all(log2(err(:, 1)./err(:, 2)) >= k-0.5)
        fprintf("Test FAILED! (order of accuracy, k = %d)\n", k);
        return
    end
end

% ---- Cell centers interpolated from the edges, as the help says ----
% The operators converge with order k, and so does the Poisson problem
% u'' = u with Dirichlet conditions, whose solution is exp(x)
for k = [2 4 6]
    err = zeros(3, 2);
    ms = [40 80];
    for r = 1 : 2
        m = ms(r);
        xf = stretch((0:m)/m)';
        xc = interpolFacesToCentersG1D(k, m)*xf;
        D = divNonUniform(k, xf);
        G = gradNonUniform(k, xc);
        d = D*exp(xf);
        err(1, r) = mx(d(2:end-1)-exp(xc(2:end-1)));
        err(2, r) = mx(G*exp(xc)-exp(xf));
        % The right-hand side is exp at the cell centers and, for the
        % boundary conditions, at the two boundaries alike
        L = D*G+robinBC(k, m, 1, 1, 0);
        err(3, r) = mx(L\exp(xc)-exp(xc));
    end
    if ~all(log2(err(:, 1)./err(:, 2)) >= k-0.5)
        fprintf("Test FAILED! (cell centers from the edges, 1-D, k = %d)\n", k);
        return
    end
end

% The same for the Poisson problem in 2-D
F = @(X, Y) sin(2*X).*exp(Y);
for k = [2 4 6]
    err = zeros(1, 2);
    ms = [20 40];
    for r = 1 : 2
        m = ms(r); n = m+2;
        xf = stretch((0:m)/m)'; yf = stretch((0:n)/n)';
        xc = interpolFacesToCentersG1D(k, m)*xf;
        yc = interpolFacesToCentersG1D(k, n)*yf;
        BC = robinBC2D(k, m, 1, n, 1, 1, 0);
        L = div2DNonUniform(k, xf, yf)*grad2DNonUniform(k, xc, yc)+BC;
        [X, Y] = ndgrid(xc, yc);
        exact = reshape(F(X, Y), [], 1);
        rhs = -3*exact;   % The Laplacian of F
        bdry = any(BC, 2);
        rhs(bdry) = exact(bdry);
        err(r) = mx(L\rhs-exact);
    end
    if ~(log2(err(1)/err(2)) >= k-0.5)
        fprintf("Test FAILED! (cell centers from the edges, 2-D, k = %d)\n", k);
        return
    end
end

fprintf("Test PASSED!\n");
