% Tests of the quadrature weights (weightsQ, weightsP, their 2-D and 3-D
% versions, and those of the non-uniform and the curvilinear grids)

addpath('../mole_MATLAB')

col2 = @(A) reshape(A', [], 1);
tol = 1e-11;
% Largest magnitude, NaN if anything is: max alone skips a NaN. The checks
% below are all written as ~(... <= ...), so that a NaN fails them.
mx = @(A) full(max(abs(A(:)))+0*sum(A(:)));
% A field of N values with no pattern, the same on every run
rough = @(N) sin(12.9*(1 : N)'.^2+0.7);
% The stretching of test16
stretch = @(s) s+0.1*sin(2*pi*s);

% 1. Exactness. A monomial of degree up to k-1 in each variable is
%    integrated to roundoff, on the smallest grid and on one with an axis of
%    more than 60 cells
for k = [2 4 6 8]
    for trial = 1 : 2
        if trial == 1
            m = 2*k+1; n = 2*k+2; o = 2*k+3;
        else
            m = 2*k+2; n = 67; o = 2*k+1;
        end
        dx = 0.37; dy = 0.21; dz = 0.5;
        % Faces, cell centers with the two boundary points, and cell centers
        xf = 0.3+dx*(0 : m)'; xi = xf(1 : m)+dx/2; xc = [xf(1); xi; xf(end)];
        yf = 0.5+dy*(0 : n)'; yi = yf(1 : n)+dy/2; yc = [yf(1); yi; yf(end)];
        zf = 0.2+dz*(0 : o)'; zi = zf(1 : o)+dz/2; zc = [zf(1); zi; zf(end)];

        Q1 = weightsQ(k, n, dy);
        P1 = weightsP(k, n, dy);
        Q2 = weightsQ2D(k, m, dx, n, dy);
        P2 = weightsP2D(k, m, dx, n, dy);
        Q3 = weightsQ3D(k, m, dx, n, dy, o, dz);
        P3 = weightsP3D(k, m, dx, n, dy, o, dz);
        if numel(Q1) ~= n+2 || numel(P1) ~= n+1 || ...
           numel(Q2) ~= (m+2)*(n+2) || numel(P2) ~= 2*m*n+m+n || ...
           numel(Q3) ~= (m+2)*(n+2)*(o+2) || ...
           numel(P3) ~= 3*m*n*o+m*n+m*o+n*o || Q1(1) ~= 0 || Q1(end) ~= 0
            fprintf("Test FAILED! (size of the weights, k = %d)\n", k);
            return
        end

        % Integral of t^p between the two ends of an axis
        integ = @(t, p) (t(end)^(p+1)-t(1)^(p+1))/(p+1);
        % The worst error in 1-D, 2-D and 3-D, kept with mx: with max, a NaN
        % among the weights would be skipped here and the test would pass
        e = zeros(1, 3);
        for i = 0 : k-1
            e(1) = mx([e(1), Q1'*yc.^i/integ(yf, i)-1, ...
                       P1'*yf.^i/integ(yf, i)-1]);
            for j = 0 : k-1
                % x^i*y^j at the centers, and a vector field with it in
                % both components, at the faces. x runs fastest
                f = kron(yc.^j, xc.^i);
                u = [kron(yi.^j, xf.^i); kron(yf.^j, xi.^i)];
                v = [ones((m+1)*n, 1); 2*ones(m*(n+1), 1)];
                exact = integ(xf, i)*integ(yf, j);
                e(2) = mx([e(2), Q2'*f/exact-1, P2'*(u.*v)/(3*exact)-1]);
                for l = 0 : k-1
                    f = kron(zc.^l, kron(yc.^j, xc.^i));
                    u = [kron(zi.^l, kron(yi.^j, xf.^i)); ...
                         kron(zi.^l, kron(yf.^j, xi.^i)); ...
                         kron(zf.^l, kron(yi.^j, xi.^i))];
                    v = [ones((m+1)*n*o, 1); 2*ones(m*(n+1)*o, 1); ...
                         4*ones(m*n*(o+1), 1)];
                    exact = integ(xf, i)*integ(yf, j)*integ(zf, l);
                    e(3) = mx([e(3), Q3'*f/exact-1, ...
                               P3'*(u.*v)/(7*exact)-1]);
                end
            end
        end
        if ~(mx(e) <= tol)
            fprintf("Test FAILED! (exactness, k = %d)\n", k);
            return
        end
    end
end

% 2. Conservation. With the weights Q, the divergence of any field adds up
%    to its flux through the boundary, to roundoff
for k = [2 4 6 8]
    m = 2*k+1; n = 2*k+3; o = 2*k+2; dx = 0.37; dy = 0.21; dz = 0.5;
    qm = weightsQ(k, m, dx); qm = qm(2 : end-1);
    qn = weightsQ(k, n, dy); qn = qn(2 : end-1);
    qo = weightsQ(k, o, dz); qo = qo(2 : end-1);

    % 1-D, and the gradient with the weights P
    v = rough(m+1); f = rough(m+2);
    e = [weightsQ(k, m, dx)'*(div(k, m, dx)*v)-(v(end)-v(1)), ...
         weightsP(k, m, dx)'*(grad(k, m, dx)*f)-(f(end)-f(1))];
    if ~(mx(e) <= tol)
        fprintf("Test FAILED! (conservation, 1-D, k = %d)\n", k);
        return
    end

    % 2-D
    v = rough(2*m*n+m+n);
    U = reshape(v(1 : (m+1)*n), m+1, n);
    V = reshape(v((m+1)*n+1 : end), m, n+1);
    flux = (U(end, :)-U(1, :))*qn+qm'*(V(:, end)-V(:, 1));
    e = weightsQ2D(k, m, dx, n, dy)'*(div2D(k, m, dx, n, dy)*v)-flux;
    if ~(abs(e) <= tol)
        fprintf("Test FAILED! (conservation, 2-D, k = %d)\n", k);
        return
    end

    % 3-D
    v = rough(3*m*n*o+m*n+m*o+n*o);
    nu = (m+1)*n*o; nv = m*(n+1)*o;
    U = reshape(v(1 : nu), m+1, n, o);
    V = reshape(v(nu+1 : nu+nv), m, n+1, o);
    W = reshape(v(nu+nv+1 : end), m, n, o+1);
    flux = kron(qo, qn)'*reshape(U(end, :, :)-U(1, :, :), [], 1) ...
          +kron(qo, qm)'*reshape(V(:, end, :)-V(:, 1, :), [], 1) ...
          +kron(qn, qm)'*reshape(W(:, :, end)-W(:, :, 1), [], 1);
    e = weightsQ3D(k, m, dx, n, dy, o, dz)' ...
       *(div3D(k, m, dx, n, dy, o, dz)*v)-flux;
    if ~(abs(e) <= tol)
        fprintf("Test FAILED! (conservation, 3-D, k = %d)\n", k);
        return
    end

    % Periodic along x: every cell weighs dx, the two ends of a row are the
    % same face, and nothing leaves through them
    v = rough(2*m*n+m+n);
    U = reshape(v(1 : (m+1)*n), m+1, n); U(end, :) = U(1, :);
    V = reshape(v((m+1)*n+1 : end), m, n+1);
    bc = {'periodic', 'none'};
    Q = weightsQ2D(k, m, dx, n, dy, bc);
    e = Q'*(div2D(k, m, dx, n, dy, bc)*[U(:); V(:)])-dx*sum(V(:, end)-V(:, 1));
    f = rough(m+2);
    P = weightsP(k, m, dx, 'periodic');
    if ~(abs(e) <= tol) || ~(abs(sum(Q)-m*dx*n*dy) <= tol) || ...
       ~(abs(P'*(grad(k, m, dx, 'periodic')*f)) <= tol) || ...
       ~(abs(sum(P)-m*dx) <= tol) || ...
       ~(abs(sum(weightsP2D(k, m, dx, n, dy, bc))-2*m*dx*n*dy) <= tol)
        fprintf("Test FAILED! (periodic weights, k = %d)\n", k);
        return
    end

    % A stretched grid, 1-D and 2-D
    xf = 0.3+1.7*stretch((0 : m)/m)'; yf = -1+0.9*stretch((0 : n)/n)';
    xc = interpolFacesToCentersG1D(k, m)*xf;
    yc = interpolFacesToCentersG1D(k, n)*yf;
    qm = weightsQNonUniform(k, xf); qm = qm(2 : end-1);
    qn = weightsQNonUniform(k, yf); qn = qn(2 : end-1);
    v = rough(m+1); f = rough(m+2);
    e = [weightsQNonUniform(k, xf)'*(divNonUniform(k, xf)*v)-(v(end)-v(1)), ...
         weightsPNonUniform(k, xc)'*(gradNonUniform(k, xc)*f)-(f(end)-f(1))];
    v = rough(2*m*n+m+n);
    U = reshape(v(1 : (m+1)*n), m+1, n);
    V = reshape(v((m+1)*n+1 : end), m, n+1);
    flux = (U(end, :)-U(1, :))*qn+qm'*(V(:, end)-V(:, 1));
    Q = weightsQ2DNonUniform(k, xf, yf);
    P = weightsP2DNonUniform(k, xc, yc, xf, yf);
    e(3) = Q'*(div2DNonUniform(k, xf, yf)*v)-flux;
    % With the weights P, the gradient of any field adds up to its values
    % on the boundary, each side with the weights of its cells
    f = rough((m+2)*(n+2));
    F = reshape(f, m+2, n+2);
    e(4) = P'*(grad2DNonUniform(k, xc, yc)*f) ...
          -(F(end, 2 : end-1)-F(1, 2 : end-1))*qn ...
          -qm'*(F(2 : end-1, end)-F(2 : end-1, 1));
    % The area of the grid, once with Q and once per component with P
    ar = (xf(end)-xf(1))*(yf(end)-yf(1));
    e(5) = sum(Q)/ar-1;
    e(6) = P'*[ones((m+1)*n, 1); 3*ones(m*(n+1), 1)]/(4*ar)-1;
    % The ticks may run either way
    e(7) = mx(flipud(weightsQNonUniform(k, flipud(xf))) ...
             -weightsQNonUniform(k, xf));
    e(8) = mx(flipud(weightsPNonUniform(k, flipud(xc))) ...
             -weightsPNonUniform(k, xc));
    if ~(mx(e) <= tol)
        fprintf("Test FAILED! (conservation, stretched grid, k = %d)\n", k);
        return
    end

    % A curved grid. The weights are the Cartesian ones on a Cartesian grid
    % and the non-uniform ones on a tensor-product grid
    [X, Y] = meshgrid(1.3+dx*(0 : m), -0.4+dy*(0 : n));
    e = mx(weightsQ2DCurv(k, X, Y)-weightsQ2D(k, m, dx, n, dy))/(dx*dy);
    [X, Y] = meshgrid(xf, yf);
    e(2) = mx(weightsQ2DCurv(k, X, Y)-Q)/mx(Q);
    if ~(mx(e) <= tol)
        fprintf("Test FAILED! (curvilinear weights, k = %d)\n", k);
        return
    end

    % A rough grid: the edges are moved by up to 30 % of a cell. At k = 8
    % the operators then measure a negative size for one of the cells, and
    % for k >= 6 a negative spacing between some of the centers, whose
    % weights are negative with them. The sums still telescope, and the
    % weights add up to the length of the grid: they would not with every
    % weight made positive
    xf = 0.3+1.7*((0 : m)'+0.3*[0; rough(m-1); 0])/m;
    xc = interpolFacesToCentersG1D(k, m)*xf;
    Q = weightsQNonUniform(k, xf);
    P = weightsPNonUniform(k, xc);
    v = rough(m+1); f = rough(m+2);
    e = [Q'*(divNonUniform(k, xf)*v)-(v(end)-v(1)), ...
         P'*(gradNonUniform(k, xc)*f)-(f(end)-f(1)), ...
         sum(Q)-1.7, sum(P)-1.7, ...
         mx(flipud(weightsQNonUniform(k, flipud(xf)))-Q), ...
         mx(flipud(weightsPNonUniform(k, flipud(xc)))-P)];
    if ~(mx(e) <= tol)
        fprintf("Test FAILED! (conservation, rough grid, k = %d)\n", k);
        return
    end

    % The discrete Gauss theorem: the Laplacian of any field, added over the
    % cells with the weights Q, is its normal derivative added over the
    % boundary, where each face weighs its length as the operators measure it
    % (with the mimetic divergence along the boundary, from the nodes).
    % div2DCurv does not conserve like this: only to order k.
    %
    % On a curved grid, and on a rough one: the unit square, with the nodes
    % inside it moved by up to 30 % of a cell. For k >= 6 some cells of the
    % rough grid have a negative area as the operators measure it, and a
    % negative weight with it. The weights still add up to the area of the
    % square
    name = {'curved', 'rough'};
    for g = 1 : 2
        [S, T] = meshgrid((0 : m)/m, (0 : n)/n);
        if g == 1
            X = (1+S).*cos(0.5*pi*T)+0.05*sin(3*T);
            Y = (1+S).*sin(0.5*pi*T)+0.05*cos(2*S);
        else
            r = reshape(rough(2*(m-1)*(n-1)), n-1, m-1, 2);
            X = S; Y = T;
            X(2 : n, 2 : m) = X(2 : n, 2 : m)+0.3/m*r(:, :, 1);
            Y(2 : n, 2 : m) = Y(2 : n, 2 : m)+0.3/n*r(:, :, 2);
        end
        [Xc, Yc] = grid2DCurv(k, X, Y);
        f = col2(exp(0.5*Xc).*sin(1.2*Yc+0.3));
        Q = weightsQ2DCurv(k, X, Y);
        Lf = lap2DCurv(k, X, Y)*f;
        inside = Q'*Lf;
        % To roundoff for the size of what is added up: the smallest cells
        % of the rough grid have the largest Laplacians
        scale = abs(Q)'*abs(Lf);
        d = reshape(neumann2DCurv(k, X, Y, 1)*f, m+2, n+2);
        Dm = div(k, m, 1); Dn = div(k, n, 1);
        qa = weightsQ(k, m, 1); qb = weightsQ(k, n, 1);
        around = (qb.*hypot(Dn*X(:, 1), Dn*Y(:, 1)))'*d(1, :)' ...
                +(qb.*hypot(Dn*X(:, end), Dn*Y(:, end)))'*d(end, :)' ...
                +(qa.*hypot(Dm*X(1, :)', Dm*Y(1, :)'))'*d(:, 1) ...
                +(qa.*hypot(Dm*X(end, :)', Dm*Y(end, :)'))'*d(:, end);
        % A left-handed grid has the same weights
        Ql = reshape(weightsQ2DCurv(k, fliplr(X), fliplr(Y)), m+2, n+2);
        Q = reshape(Q, m+2, n+2);
        if ~(abs(inside-around) <= tol*scale) || ...
           ~(mx(Ql-flipud(Q)) <= tol*mx(Q)) || ...
           (g == 2 && ~(abs(sum(Q(:))-1) <= tol))
            fprintf("Test FAILED! (Gauss theorem on a %s grid, k = %d)\n", ...
                    name{g}, k);
            return
        end
    end
end

% In 3-D, on a stretched grid: conservation, and the curvilinear weights
% are the non-uniform ones. On a sheared grid every cell has the same
% volume: the one here is left-handed, and the weights are still positive.
% On a rough grid, the unit cube with the nodes inside it moved by up to
% 30 % of a cell, the weights add up to the volume of the cube: at k = 4
% some of its cells have a negative volume as the operators measure it
for k = [2 4]
    m = 2*k+1; n = 2*k+2; o = 2*k+3;
    xf = 0.3+1.7*stretch((0 : m)/m)'; yf = -1+0.9*stretch((0 : n)/n)';
    zf = 2*stretch((0 : o)/o)';
    xc = interpolFacesToCentersG1D(k, m)*xf;
    yc = interpolFacesToCentersG1D(k, n)*yf;
    zc = interpolFacesToCentersG1D(k, o)*zf;
    qm = weightsQNonUniform(k, xf); qm = qm(2 : end-1);
    qn = weightsQNonUniform(k, yf); qn = qn(2 : end-1);
    qo = weightsQNonUniform(k, zf); qo = qo(2 : end-1);
    Q = weightsQ3DNonUniform(k, xf, yf, zf);
    P = weightsP3DNonUniform(k, xc, yc, zc, xf, yf, zf);

    v = rough(3*m*n*o+m*n+m*o+n*o);
    nu = (m+1)*n*o; nv = m*(n+1)*o;
    U = reshape(v(1 : nu), m+1, n, o);
    V = reshape(v(nu+1 : nu+nv), m, n+1, o);
    W = reshape(v(nu+nv+1 : end), m, n, o+1);
    flux = kron(qo, qn)'*reshape(U(end, :, :)-U(1, :, :), [], 1) ...
          +kron(qo, qm)'*reshape(V(:, end, :)-V(:, 1, :), [], 1) ...
          +kron(qn, qm)'*reshape(W(:, :, end)-W(:, :, 1), [], 1);
    e = Q'*(div3DNonUniform(k, xf, yf, zf)*v)-flux;

    f = rough((m+2)*(n+2)*(o+2));
    F = reshape(f, m+2, n+2, o+2);
    F = F(:, 2 : end-1, 2 : end-1); G = reshape(f, m+2, n+2, o+2);
    H = G(2 : end-1, 2 : end-1, :); G = G(2 : end-1, :, 2 : end-1);
    e(2) = P'*(grad3DNonUniform(k, xc, yc, zc)*f) ...
          -kron(qo, qn)'*reshape(F(end, :, :)-F(1, :, :), [], 1) ...
          -kron(qo, qm)'*reshape(G(:, end, :)-G(:, 1, :), [], 1) ...
          -kron(qn, qm)'*reshape(H(:, :, end)-H(:, :, 1), [], 1);

    [X, Y, Z] = meshgrid(xf, yf, zf);
    e(3) = mx(weightsQ3DCurv(k, X, Y, Z)-Q)/mx(Q);

    A = [2 0.6 -0.3; 0.3 1.5 0.4; -0.2 0.5 -1.8]; % Columns: the sides
    [S, T, V] = meshgrid((0 : m)/m, (0 : n)/n, (0 : o)/o);
    X = A(1, 1)*S+A(1, 2)*T+A(1, 3)*V;
    Y = A(2, 1)*S+A(2, 2)*T+A(2, 3)*V;
    Z = A(3, 1)*S+A(3, 2)*T+A(3, 3)*V;
    e(4) = mx(weightsQ3DCurv(k, X, Y, Z)/abs(det(A)) ...
             -weightsQ3D(k, m, 1/m, n, 1/n, o, 1/o))*m*n*o;
    if numel(Q) ~= (m+2)*(n+2)*(o+2) || ...
       numel(P) ~= 3*m*n*o+m*n+m*o+n*o || ~(mx(e) <= tol)
        fprintf("Test FAILED! (stretched and sheared grids, 3-D, k = %d)\n", k);
        return
    end

    r = reshape(rough(3*(m-1)*(n-1)*(o-1)), n-1, m-1, o-1, 3);
    X = S; Y = T; Z = V;
    X(2 : n, 2 : m, 2 : o) = X(2 : n, 2 : m, 2 : o)+0.3/m*r(:, :, :, 1);
    Y(2 : n, 2 : m, 2 : o) = Y(2 : n, 2 : m, 2 : o)+0.3/n*r(:, :, :, 2);
    Z(2 : n, 2 : m, 2 : o) = Z(2 : n, 2 : m, 2 : o)+0.3/o*r(:, :, :, 3);
    if ~(abs(sum(weightsQ3DCurv(k, X, Y, Z))-1) <= tol)
        fprintf("Test FAILED! (rough grid, 3-D, k = %d)\n", k);
        return
    end
end

% On uneven ticks, with the midpoints of the edges as cell centers. Four
% times. In the first three the 2k+1 cells that the weights Q take at least
% are along x, then along y, then along z, with one more and two more along
% the axes that follow; and the ticks of y, then of z, then of x decrease. In
% the fourth every axis has the fewest cells, and its ticks decrease
centers = @(e) [e(1); (e(1 : end-1)+e(2 : end))/2; e(end)];
inner = @(v) v(2 : end-1);
outer = @(a, b, c) reshape(reshape(a*b', [], 1)*c', ...
                           numel(a), numel(b), numel(c));
for k = [2 4 6 8]
    for trial = 1 : 4
        cells = 2*k+1+[0 1 2; 2 0 1; 1 2 0; 0 0 0];
        m = cells(trial, 1); n = cells(trial, 2); o = cells(trial, 3);
        xf = cumsum([0 0.3+0.2*abs(sin(7.3*(1 : m)))])';
        yf = cumsum([-1 0.2+0.1*abs(sin(3.1*(1 : n)))])';
        zf = cumsum([0.5 0.1+0.3*abs(sin(5.7*(1 : o)))])';
        if any(trial == [3 4])
            xf = flipud(xf);
        end
        if any(trial == [1 4])
            yf = flipud(yf);
        end
        if any(trial == [2 4])
            zf = flipud(zf);
        end
        xc = centers(xf); yc = centers(yf); zc = centers(zf);

        % 1-D, along each axis. The weights add up to the length of the
        % grid, whichever way the ticks run, and the sums telescope: to the
        % last value less the first one, and to the opposite if the ticks
        % decrease. The weights P take one cell fewer, 2k: so they do with
        % the cells of the same edges but the last
        edges = {xf, yf, zf};
        Q1 = cell(1, 3); P1 = cell(1, 3);
        e = 0;
        for a = 1 : 3
            t = edges{a}; c = centers(t); cs = centers(t(1 : end-1));
            s = sign(t(end)-t(1));
            v = rough(numel(t)); f = rough(numel(c)); fs = rough(numel(cs));
            Q1{a} = weightsQNonUniform(k, t);
            P1{a} = weightsPNonUniform(k, c);
            Ps = weightsPNonUniform(k, cs);
            e = mx([e, sum(Q1{a})-abs(t(end)-t(1)), ...
                    sum(P1{a})-abs(t(end)-t(1)), ...
                    sum(Ps)-abs(cs(end)-cs(1)), ...
                    Q1{a}'*(divNonUniform(k, t)*v)-s*(v(end)-v(1)), ...
                    P1{a}'*(gradNonUniform(k, c)*f)-s*(f(end)-f(1)), ...
                    Ps'*(gradNonUniform(k, cs)*fs)-s*(fs(end)-fs(1))]);
        end
        if ~(e <= tol)
            fprintf("Test FAILED! (uneven ticks, 1-D, k = %d)\n", k);
            return
        end

        % 2-D and 3-D. The weight of a cell is the product of its weights
        % along the axes, and that of a face is its weight P along its
        % normal times its weights Q along the other axes. They add up to
        % the area of the grid and to its volume, the faces once per
        % component
        qm = Q1{1}; qn = Q1{2}; qo = Q1{3};
        pm = P1{1}; pn = P1{2}; po = P1{3};
        ar = abs((xf(end)-xf(1))*(yf(end)-yf(1)));
        vol = ar*abs(zf(end)-zf(1));

        Q = weightsQ2DNonUniform(k, xf, yf);
        P = weightsP2DNonUniform(k, xc, yc, xf, yf);
        nu = (m+1)*n;
        if numel(Q) ~= (m+2)*(n+2) || numel(P) ~= 2*m*n+m+n
            fprintf("Test FAILED! (uneven ticks, size in 2-D, k = %d)\n", k);
            return
        end
        e = [mx(reshape(Q, m+2, n+2)-qm*qn'), ...
             mx(reshape(P(1 : nu), m+1, n)-pm*inner(qn)'), ...
             mx(reshape(P(nu+1 : end), m, n+1)-inner(qm)*pn'), ...
             sum(Q)/ar-1, sum(P(1 : nu))/ar-1, sum(P(nu+1 : end))/ar-1];
        if ~(mx(e) <= tol)
            fprintf("Test FAILED! (uneven ticks, 2-D, k = %d)\n", k);
            return
        end

        Q = weightsQ3DNonUniform(k, xf, yf, zf);
        P = weightsP3DNonUniform(k, xc, yc, zc, xf, yf, zf);
        nu = (m+1)*n*o; nv = m*(n+1)*o;
        if numel(Q) ~= (m+2)*(n+2)*(o+2) || numel(P) ~= 3*m*n*o+m*n+m*o+n*o
            fprintf("Test FAILED! (uneven ticks, size in 3-D, k = %d)\n", k);
            return
        end
        e = [mx(reshape(Q, m+2, n+2, o+2)-outer(qm, qn, qo)), ...
             mx(reshape(P(1 : nu), m+1, n, o) ...
                -outer(pm, inner(qn), inner(qo))), ...
             mx(reshape(P(nu+1 : nu+nv), m, n+1, o) ...
                -outer(inner(qm), pn, inner(qo))), ...
             mx(reshape(P(nu+nv+1 : end), m, n, o+1) ...
                -outer(inner(qm), inner(qn), po)), ...
             sum(Q)/vol-1, sum(P(1 : nu))/vol-1, ...
             sum(P(nu+1 : nu+nv))/vol-1, sum(P(nu+nv+1 : end))/vol-1];
        if ~(mx(e) <= tol)
            fprintf("Test FAILED! (uneven ticks, 3-D, k = %d)\n", k);
            return
        end
    end
end

% The sign of the weights is that of their sum, which is the volume of the
% grid, and not that of the sum of the volumes of its cells. With every node
% of the unit cube moved by up to 30 % of a cell, the boundary too, the
% latter is negative on this grid at k = 8. The grid is still right-handed,
% and its weights add up to a positive number
m = 18; n = 17; o = 17;
[S, T, V] = meshgrid((0 : m)/m, (0 : n)/n, (0 : o)/o);
r = reshape(rough(3*numel(S)), n+1, m+1, o+1, 3);
Q = weightsQ3DCurv(8, S+0.3/m*r(:, :, :, 1), T+0.3/n*r(:, :, :, 2), ...
                   V+0.3/o*r(:, :, :, 3));
if ~(sum(Q) > 0)
    fprintf("Test FAILED! (handedness of a rough grid, 3-D, k = 8)\n");
    return
end

% 3. Order of accuracy. Not on a uniform grid: the error of an integral is
%    one number, which may cross zero between two grids (exp(x) shows a rate
%    of 0.7 there at k = 4). On a stretched grid and on a curved one the rate
%    from 40 to 80 cells is k
%
% The integral of exp(x+y) over the curved grid of test7, by Gauss-Legendre
% quadrature in the logical square: 5 points in each of 20 intervals per axis
g = [-0.9061798459386640; -0.5384693101056831; 0; ...
     0.5384693101056831; 0.9061798459386640];
w = [0.2369268850561891; 0.4786286704993665; 0.5688888888888889; ...
     0.4786286704993665; 0.2369268850561891];
s = reshape((repmat(0 : 19, 5, 1)+(repmat(g, 1, 20)+1)/2)/20, [], 1);
w = repmat(w, 20, 1)/40;
[S, T] = meshgrid(s, s);
xs = cos(0.5*pi*T); ys = sin(0.5*pi*T)-0.1*sin(2*S);
xt = -0.5*pi*(1+S).*sin(0.5*pi*T)+0.15*cos(3*T);
yt = 0.5*pi*(1+S).*cos(0.5*pi*T);
X = (1+S).*cos(0.5*pi*T)+0.05*sin(3*T);
Y = (1+S).*sin(0.5*pi*T)+0.05*cos(2*S);
exact = w'*(exp(X+Y).*abs(xs.*yt-xt.*ys))*w;

for k = [2 4 6]
    err = zeros(3, 2);
    N = [40 80];
    for r = 1 : 2
        m = N(r);
        xf = stretch((0 : m)/m)';
        xc = interpolFacesToCentersG1D(k, m)*xf;
        err(1, r) = abs(weightsQNonUniform(k, xf)'*exp(xc)-(exp(1)-1));
        err(2, r) = abs(weightsPNonUniform(k, xc)'*exp(xf)-(exp(1)-1));

        [S, T] = meshgrid((0 : m)/m, (0 : m+2)/(m+2));
        X = (1+S).*cos(0.5*pi*T)+0.05*sin(3*T);
        Y = (1+S).*sin(0.5*pi*T)+0.05*cos(2*S);
        [Xc, Yc] = grid2DCurv(k, X, Y);
        err(3, r) = abs(weightsQ2DCurv(k, X, Y)'*col2(exp(Xc+Yc))-exact);
    end
    if ~all(log2(err(:, 1)./err(:, 2)) >= k-0.5)
        fprintf("Test FAILED! (order of accuracy, k = %d)\n", k);
        return
    end
end

% 4. The weights are the ones of the C++ library, whose test14 has these
%    same numbers: the weights of the cells and of the faces of 2k+1 and of
%    75 cells of step 0.4, and those of a curved grid, each added up with
%    the square roots of 1, 2, 3, ... as coefficients
ref = [3.9327288360899777 3.652870477387828 177.94302072591978 ...
       176.41729463415993 12.497997580871679; ...
       8.583457438389571 8.1653927711627325 177.93753810160837 ...
       176.41335666415506 18.625261910872393; ...
       14.234077615069495 13.701930503436504 177.93737735719117 ...
       176.41378021870446 24.708230199847847; ...
       20.729251002112139 20.097858085718961 177.93730998136709 ...
       176.41388663553909 30.779442479698133];
for i = 1 : 4
    k = 2*i;
    val = zeros(1, 5);
    Q = weightsQ(k, 2*k+1, 0.4); val(1) = sqrt(1 : numel(Q))*Q;
    P = weightsP(k, 2*k+1, 0.4); val(2) = sqrt(1 : numel(P))*P;
    Q = weightsQ(k, 75, 0.4); val(3) = sqrt(1 : numel(Q))*Q;
    P = weightsP(k, 75, 0.4); val(4) = sqrt(1 : numel(P))*P;
    [S, T] = meshgrid((0 : 2*k+1)/(2*k+1), (0 : 2*k+3)/(2*k+3));
    X = (1+S).*cos(0.5*pi*T)+0.05*sin(3*T);
    Y = (1+S).*sin(0.5*pi*T)+0.05*cos(2*S);
    Q = weightsQ2DCurv(k, X, Y); val(5) = sqrt(1 : numel(Q))*Q;
    if ~(mx(val./ref(i, :)-1) <= tol)
        fprintf("Test FAILED! (weights of the C++ library, k = %d)\n", k);
        return
    end
end

fprintf("Test PASSED!\n");
