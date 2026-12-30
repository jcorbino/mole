% Tests for the non-uniform operators (divNonUniform, gradNonUniform and their
% 2D and 3D counterparts)
%
%   1. On uniform ticks they are the uniform operators
%   2. On any ticks they are exact for fields that are linear along each
%      axis, whichever way the ticks run and whichever axis has more cells,
%      down to the fewest cells that they take
%   3. On smoothly stretched ticks they converge with order k
%   4. So they do with the cell centers interpolated from the edges, and so
%      does the Poisson problem built on them, in 1-D and in 2-D

addpath('../mole_MATLAB')

tol = 1e-9;

% The checks are written as ~(... <= ...), so that a NaN fails them
mx = @(A) full(max(abs(A(:)))+0*sum(A(:)));
% The midpoints of the cells of some edges, between the two boundaries
centers = @(e) [e(1); (e(1:end-1)+e(2:end))/2; e(end)];
% A vector without its two ends, and with zeros there
inner = @(v) v(2:end-1);
noEnds = @(v) [0; v(2:end-1); 0];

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

    % ---- Fields that are linear along each axis, on uneven ticks ----
    % The cell centers are the midpoints of the edges. Four times. In the
    % first three the 2k+1 cells that the divergence takes at least are
    % along x, then along y, then along z, with one more and two more along
    % the axes that follow; and the ticks of y, then of z, then of x
    % decrease. In the fourth every axis has the fewest cells, and its ticks
    % decrease. The gradient takes one cell fewer, 2k: it gets the cells of
    % the same edges but the last
    for trial = 1 : 4
        cells = 2*k+1+[0 1 2; 2 0 1; 1 2 0; 0 0 0];
        m = cells(trial, 1); n = cells(trial, 2); o = cells(trial, 3);
        xf = cumsum([0 0.3+0.2*abs(sin(7.3*(1:m)))])';
        yf = cumsum([-1 0.2+0.1*abs(sin(3.1*(1:n)))])';
        zf = cumsum([0.5 0.1+0.3*abs(sin(5.7*(1:o)))])';
        if any(trial == [3 4])
            xf = flipud(xf);
        end
        if any(trial == [1 4])
            yf = flipud(yf);
        end
        if any(trial == [2 4])
            zf = flipud(zf);
        end
        % The centers of the divergence, and those of the gradient
        xa = centers(xf); ya = centers(yf); za = centers(zf);
        xc = centers(xf(1:end-1));
        yc = centers(yf(1:end-1));
        zc = centers(zf(1:end-1));

        % 1-D, along each axis, with the ticks as a row. The rows of the
        % divergence at the two boundaries are empty
        ticks = {xf, yf, zf};
        e = 0;
        for a = 1 : 3
            t = ticks{a};
            c = centers(t(1:end-1));
            d = divNonUniform(k, t')*(2+3*t);
            g = gradNonUniform(k, c')*(2+3*c);
            e = mx([e; d(2:end-1)-3; d([1 end]); g-3]);
        end
        if ~(e <= tol)
            fprintf("Test FAILED! (linear fields, 1-D, k = %d)\n", k);
            return
        end

        % 2-D: the field (1+2x)(3-y), and for the divergence a vector field
        % with it in both components. The derivative along x is 2(3-y) and
        % the one along y is -(1+2x): each changes along the other axis, so
        % that the order of the entries shows. The factors: at the edges,
        % at the centers of the divergence and at those of the gradient
        pf = 1+2*xf; pa = 1+2*xa; pc = 1+2*xc;
        qf = 3-yf; qa = 3-ya; qc = 3-yc;
        g = grad2DNonUniform(k, xc, yc)*kron(qc, pc);
        want = [kron(inner(qc), 2*ones(m, 1)); kron(-ones(n, 1), inner(pc))];
        e = mx(g-want);
        % The rows of the divergence on the boundary are empty: ones at the
        % cells of each axis, and zeros at its two boundaries
        cm = noEnds(ones(m+2, 1));
        cn = noEnds(ones(n+2, 1));
        co = noEnds(ones(o+2, 1));
        d = div2DNonUniform(k, xf, yf)* ...
            [kron(inner(qa), pf); kron(qf, inner(pa))];
        want = kron(noEnds(qa), 2*cm)-kron(cn, noEnds(pa));
        e = mx([e; d-want]);
        if ~(e <= tol)
            fprintf("Test FAILED! (linear fields, 2-D, k = %d)\n", k);
            return
        end

        % 3-D: the field (1+2x)(3-y)(2+z/2)
        rf = 2+zf/2; ra = 2+za/2; rc = 2+zc/2;
        g = grad3DNonUniform(k, xc, yc, zc)*kron(rc, kron(qc, pc));
        want = [kron(inner(rc), kron(inner(qc), 2*ones(m, 1))); ...
                kron(inner(rc), kron(-ones(n, 1), inner(pc))); ...
                kron(ones(o, 1)/2, kron(inner(qc), inner(pc)))];
        e = mx(g-want);
        d = div3DNonUniform(k, xf, yf, zf)* ...
            [kron(inner(ra), kron(inner(qa), pf)); ...
             kron(inner(ra), kron(qf, inner(pa))); ...
             kron(rf, kron(inner(qa), inner(pa)))];
        want = kron(noEnds(ra), kron(noEnds(qa), 2*cm)) ...
              -kron(noEnds(ra), kron(cn, noEnds(pa))) ...
              +kron(co/2, kron(noEnds(qa), noEnds(pa)));
        e = mx([e; d-want]);
        if ~(e <= tol)
            fprintf("Test FAILED! (linear fields, 3-D, k = %d)\n", k);
            return
        end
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
