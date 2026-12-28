function [err, balance] = poissonRefined2D(k, sx, sy, h, p, r, u, f)
% Solves Laplacian(u) = f on a rectangle, with u given on its boundary, on
% a grid of which one block is refined. Returns the largest error at the
% cell centers and the defect of the flux balance. Used by test19.m
%
% Parameters:
%                k : Order of accuracy
%           sx, sy : Coarse cells of each strip of blocks along x and along
%                    y. The rectangle starts at the origin and is cut into
%                    numel(sx) by numel(sy) blocks; a strip needs at least
%                    2k+1 cells
%                h : Size of a coarse cell
%                p : Block that is refined, [i j]
%                r : Fine cells per coarse cell in that block
%             u, f : Exact solution and its Laplacian, functions of (x, y)
%
% Every block is a uniform grid with its own operators and Dirichlet rows,
% lap2D+robinBC2D(..., 1, 0). The values on a side that two blocks share
% are unknowns too, one per coarse face, and their equations are the flux
% balances across those faces:
%
%      [ blkdiag(A)  -T ] [ v ]   [ g ]
%      [ B            0 ] [ e ] = [ 0 ]
%
% T puts the edge values e on the side points of each block, through
% interpolCoarseToFine1D for the refined one. B is the flux of the block on
% one side of a face minus that of the block on the other, through
% interpolFineToCoarse1D for the refined one. No operator reads the four
% corners of a block, which stay at zero.
%
% balance is the Laplacian added up over the cells with the weights Q,
% minus the flux through the boundary of the rectangle, over the size of
% that flux. The coupling is conservative, so it is zero to roundoff.

    X0 = h*[0 cumsum(sx)]; nx = numel(sx);
    Y0 = h*[0 cumsum(sy)]; ny = numel(sy);
    nb = nx*ny;

    % Numbers of the edge values, one per coarse face. ev{i, j} are those
    % of the left side of block (i, j) and eh{i, j} those of its bottom
    % side; the sides on the boundary of the rectangle have none
    ne = 0;
    ev = cell(nx+1, ny);
    eh = cell(nx, ny+1);
    for j = 1 : ny
        for i = 1 : nx
            if i < nx
                ev{i+1, j} = ne+(1 : sy(j)); ne = ne+sy(j);
            end
            if j < ny
                eh{i, j+1} = ne+(1 : sx(i)); ne = ne+sx(i);
            end
        end
    end

    A = cell(1, nb); G = cell(1, nb); B = cell(1, nb); T = cell(nb, 1);
    S = cell(1, nb); w = cell(1, nb);
    g = cell(nb, 1); exact = cell(nb, 1); inside = cell(nb, 1);

    b = 0;
    for j = 1 : ny
        for i = 1 : nx
            b = b+1;
            if isequal([i j], p)
                q = r;
            else
                q = 1;
            end
            m = q*sx(i); n = q*sy(j); d = h/q;
            N = (m+2)*(n+2);
            [X, Y] = ndgrid(X0(i)+d*[0 (1 : m)-0.5 m], ...
                            Y0(j)+d*[0 (1 : n)-0.5 n]);

            L = lap2D(k, m, d, n, d);
            G{b} = grad2D(k, m, d, n, d);
            qx = weightsQ(k, m, d);
            qy = weightsQ(k, n, d);

            % Points and faces of the left, right, bottom and top sides
            c = reshape(1 : N, m+2, n+2);
            fu = reshape(1 : (m+1)*n, m+1, n);
            fv = (m+1)*n+reshape(1 : m*(n+1), m, n+1);
            points = {c(1, 2 : end-1), c(end, 2 : end-1), ...
                      c(2 : end-1, 1), c(2 : end-1, end)};
            faces = {fu(1, :), fu(end, :), fv(:, 1), fv(:, end)};
            edges = {ev{i, j}, ev{i+1, j}, eh{i, j}, eh{i, j+1}};
            weights = {qy, qy, qx, qx};
            outward = [-1 1 -1 1];

            cells = false(m+2, n+2);
            cells(2 : end-1, 2 : end-1) = true;
            inside{b} = cells(:);
            exact{b} = reshape(u(X, Y), N, 1);
            g{b} = reshape(f(X, Y), N, 1);
            g{b}(~inside{b}) = 0;

            t = sparse(N, ne);
            s = sparse(ne, size(G{b}, 1));
            w{b} = zeros(1, size(G{b}, 1));
            for a = 1 : 4
                e = edges{a};
                me = numel(e);
                if me == 0 % On the boundary of the rectangle
                    g{b}(points{a}) = exact{b}(points{a});
                    w{b}(faces{a}) = outward(a)*weights{a}(2 : end-1);
                elseif q == 1 % A coarse block
                    t(points{a}, e) = speye(me);
                    s(e, faces{a}) = outward(a)*speye(me);
                else % The refined block
                    t(points{a}, e) = interpolCoarseToFine1D(k, me, r);
                    s(e, faces{a}) = ...
                        outward(a)*interpolFineToCoarse1D(k, me, r);
                end
            end

            A{b} = L+robinBC2D(k, m, d, n, d, 1, 0);
            T{b} = t;
            B{b} = s*G{b};
            S{b} = kron(qy, qx)'*L;
        end
    end

    M = [blkdiag(A{:}), -vertcat(T{:}); horzcat(B{:}), sparse(ne, ne)];
    z = M\[vertcat(g{:}); zeros(ne, 1)];
    v = z(1 : end-ne);

    inside = vertcat(inside{:});
    exact = vertcat(exact{:});
    e = abs(v(inside)-exact(inside));
    err = max(e);
    if any(isnan(e)) % max skips a NaN
        err = NaN;
    end

    flux = [w{:}]'.*(blkdiag(G{:})*v);
    balance = abs([S{:}]*v-sum(flux))/sum(abs(flux));
end
