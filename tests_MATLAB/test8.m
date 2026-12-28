% Structure and nullity of the PERIODIC operators (1D, 2D and 3D)
%
%   1. D, G and L annihilate a constant field, as in the default operators
%   2. The two boundary-node rows of a periodic divergence are identical --
%      they are the same physical point
%   3. A periodic gradient leaves the boundary columns empty: a periodic
%      problem carries no independent boundary unknowns
%   4. At its boundary nodes, a periodic divergence in 2D and 3D takes the
%      components along the other axes from across the seam at order k
%   5. The periodic Laplacian is the periodic divergence of the periodic
%      gradient, also when only some of the axes are periodic

addpath('../mole_MATLAB')

tol = 1e-10;

% The checks are written as ~(... <= tol), so that a NaN fails them

% Largest magnitude in A, and NaN if any of its entries is: max skips a NaN
mx = @(A) full(max(abs(A(:)))+0*sum(A(:)));

% ---- 1D ----
for k = [2 4 6 8]
    m = 2*k+1;
    dx = 0.7;

    D = div(k, m, dx, 'periodic');
    G = grad(k, m, dx, 'periodic');
    L = lap(k, m, dx, 'periodic');

    if ~(norm(D*ones(m+1, 1)) <= tol) || ~(norm(G*ones(m+2, 1)) <= tol) || ...
       ~(norm(L*ones(m+2, 1)) <= tol)
        fprintf("Test FAILED! (nullity, 1-D, k = %d)\n", k);
        return
    end

    % The west and east boundary nodes are the same point, so the rows agree
    if ~(norm(full(D(1, :)-D(end, :))) <= tol)
        fprintf("Test FAILED! (boundary rows of D, k = %d)\n", k);
        return
    end

    % No independent boundary unknowns, so those columns are empty
    if ~(norm(full(G(:, 1))) <= tol) || ~(norm(full(G(:, end))) <= tol)
        fprintf("Test FAILED! (boundary columns of G, k = %d)\n", k);
        return
    end

    % The Laplacian is the divergence of the gradient, both of them periodic
    if ~(mx(L-D*G) <= tol*mx(L))
        fprintf("Test FAILED! (L is not D*G, 1-D, k = %d)\n", k);
        return
    end
end

% ---- 2D ----
for k = [2 4 6 8]
    m = 2*k+1;
    n = 2*k+3;
    dx = 0.7; dy = 1.3;

    D = div2D(k, m, dx, n, dy, 'periodic');
    G = grad2D(k, m, dx, n, dy, 'periodic');
    L = lap2D(k, m, dx, n, dy, 'periodic');

    nfaces = (m+1)*n+m*(n+1);
    ncells = (m+2)*(n+2);

    if ~isequal(size(D), [ncells nfaces]) || ~isequal(size(G), [nfaces ncells])
        fprintf("Test FAILED! (dimensions, 2-D, k = %d)\n", k);
        return
    end

    if ~(norm(D*ones(nfaces, 1)) <= tol) || ~(norm(G*ones(ncells, 1)) <= tol) || ...
       ~(norm(L*ones(ncells, 1)) <= tol)
        fprintf("Test FAILED! (nullity, 2-D, k = %d)\n", k);
        return
    end

    % L is D*G, with every axis periodic and with only one of them
    for bc = {'periodic', {'periodic', 'none'}, {'none', 'periodic'}}
        L = lap2D(k, m, dx, n, dy, bc{1});
        DG = div2D(k, m, dx, n, dy, bc{1})*grad2D(k, m, dx, n, dy, bc{1});
        if ~(mx(L-DG) <= tol*mx(L))
            fprintf("Test FAILED! (L is not D*G, 2-D, k = %d)\n", k);
            return
        end
    end
end

% ---- 3D ----
for k = [2 4]
    m = 2*k+1;
    n = 2*k+2;
    o = 2*k+3;
    dx = 0.7; dy = 1.3; dz = 0.9;

    D = div3D(k, m, dx, n, dy, o, dz, 'periodic');
    G = grad3D(k, m, dx, n, dy, o, dz, 'periodic');
    L = lap3D(k, m, dx, n, dy, o, dz, 'periodic');

    nfaces = (m+1)*n*o+m*(n+1)*o+m*n*(o+1);
    ncells = (m+2)*(n+2)*(o+2);

    if ~isequal(size(D), [ncells nfaces]) || ~isequal(size(G), [nfaces ncells])
        fprintf("Test FAILED! (dimensions, 3-D, k = %d)\n", k);
        return
    end

    if ~(norm(D*ones(nfaces, 1)) <= tol) || ~(norm(G*ones(ncells, 1)) <= tol) || ...
       ~(norm(L*ones(ncells, 1)) <= tol)
        fprintf("Test FAILED! (nullity, 3-D, k = %d)\n", k);
        return
    end

    % L is D*G, with every axis periodic and with only some of them
    for bc = {'periodic', {'periodic', 'none', 'periodic'}, ...
              {'none', 'periodic', 'none'}}
        L = lap3D(k, m, dx, n, dy, o, dz, bc{1});
        DG = div3D(k, m, dx, n, dy, o, dz, bc{1})* ...
             grad3D(k, m, dx, n, dy, o, dz, bc{1});
        if ~(mx(L-DG) <= tol*mx(L))
            fprintf("Test FAILED! (L is not D*G, 3-D, k = %d)\n", k);
            return
        end
    end
end

% ---- The boundary nodes of a periodic divergence ----
% A boundary node of a periodic axis takes the components along the other
% axes from the cells that straddle the seam, by a midpoint interpolation
% of order k. Take one component as x*s^d and the others as zero, x running
% along that component's own axis and s being the signed distance to the
% seam of another one: at a node of that seam the divergence is 0^d for
% d < k, and it is not for d = k
for dim = [2 3]
    for k = [2 4 6 8]
        N = 2*k+(1 : dim);
        h = [0.7 1.3 0.9];
        if dim == 2
            D = div2D(k, N(1), h(1), N(2), h(2), 'periodic');
        else
            D = div3D(k, N(1), h(1), N(2), h(2), N(3), h(3), 'periodic');
        end
        s = cell(1, dim); xf = cell(1, dim);
        for a = 1 : dim
            s{a} = ((1 : N(a))-0.5)*h(a);
            far = s{a} > N(a)*h(a)/2;
            s{a}(far) = s{a}(far)-N(a)*h(a);
            xf{a} = (0 : N(a))*h(a);
        end
        stride = cumprod([1 N(1 : end-1)+2]);
        worst = zeros(dim, dim, k);
        least = Inf;
        for c = 1 : dim                 % The component
            % The faces of this component: nodes along c, centers across
            g = s; g{c} = xf{c};
            A = cell(1, dim);
            [A{:}] = ndgrid(g{:});
            before = 0;
            for q = 1 : c-1
                before = before+prod(N+((1 : dim) == q));
            end
            for a = [1 : c-1, c+1 : dim]   % The periodic axis it is lifted along
                for d = 0 : k
                    f = A{c}.*A{a}.^d;
                    F = sparse(before+(1 : numel(f))', 1, f(:), size(D, 2), 1);
                    for e = [1 N(a)+2]
                        % A cell in the middle of the grid, but on the seam of a
                        idx = (k+2)*ones(1, dim);
                        idx(a) = e;
                        row = D(1+sum((idx-1).*stride), :);
                        v = full(row*F);
                        scale = full(abs(row)*abs(F));
                        % The larger (or the smaller) of the two, and a NaN
                        % if the new one is: max and min would skip it
                        if d < k
                            err = abs(v-(d == 0))/max(scale, 1);
                            if err > worst(c, a, d+1) || isnan(err)
                                worst(c, a, d+1) = err;
                            end
                        else
                            rel = abs(v)/scale;
                            if rel < least || isnan(rel)
                                least = rel;
                            end
                        end
                    end
                end
            end
        end
        if ~all(worst(:) <= tol) || ~(least > 1e-6)
            fprintf("Test FAILED! (boundary nodes of D, %d-D, k = %d)\n", dim, k);
            return
        end
    end
end

fprintf("Test PASSED!\n");
