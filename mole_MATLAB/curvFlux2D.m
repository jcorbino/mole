function f = curvFlux2D(k, X, Y, fluxes)
% Returns the flux of the gradient across the faces of a two-dimensional
% curvilinear grid, and what else lap2DCurv and neumann2DCurv are made of.
% Internal to the curvilinear mimetic operators
%
% Parameters:
%                k : Order of accuracy
%                X : x-coordinates (physical) of meshgrid
%                Y : y-coordinates (physical) of meshgrid
%           fluxes : (optional) false to leave Fu and Fv out: they take
%                    most of the time, and the areas need neither.
%                    Default: true
%
% Returns a struct with fields:
%
%             m, n : Number of nodes along xi and along eta
%                s : Handedness of the grid, 1 or -1
%             a, b : One-dimensional operators along xi and along eta (see
%                    curvOperators1D)
%               xc : {x, y} of the centers, as columns
%           au, av : Area vectors of the u-faces and of the v-faces, {x, y}
%                    components as columns: a_xi = (y_eta, -x_eta) and
%                    a_eta = (-y_xi, x_xi), from the nodes
%           Fu, Fv : Operators that take a scalar field at the centers and
%                    return a_xi . grad f at the u-faces and
%                    a_eta . grad f at the v-faces
%           De, Dn : Mimetic divergence along xi, u-faces to centers, and
%                    along eta, v-faces to centers
%                J : Area of the cells, at the centers
%            cells : Logical mask of the cell centers among the centers
%
% The gradient at a face is that of grad2DCurv, both components of it (see
% curvChainRule). The area vectors come from the nodes with the mimetic
% divergence, which makes the discrete surface of every cell closed:
% De*au + Dn*av vanishes.

    if nargin < 4
        fluxes = true;
    end

    assert(ismatrix(X) && isequal(size(X), size(Y)), ...
                                   'X and Y must be matrices of the same size');

    % Number of nodes along eta and along xi
    [n, m] = size(X);

    % The grid is first moved to its centroid (see grad2DCurv)
    X = X-mean(X(:));
    Y = Y-mean(Y(:));
    [Xc, Yc, Xu, Yu, Xv, Yv] = grid2DCurv(k, X, Y);

    % Coordinates of the nodes, of the centers and of the faces
    x = {mole_column(X), mole_column(Y)};
    xc = {mole_column(Xc), mole_column(Yc)};
    xu = {mole_column(Xu), mole_column(Yu)};
    xv = {mole_column(Xv), mole_column(Yv)};

    % One-dimensional operators along xi and along eta
    a = curvOperators1D(k, m-1);
    b = curvOperators1D(k, n-1);

    % Area vectors of the faces: the edge between the two nodes of a face,
    % turned by 90 degrees
    Tu = kron(b.S*b.D, speye(m));
    Tv = kron(speye(n), a.S*a.D);
    au = {curvMetric(Tu, x{2}), -curvMetric(Tu, x{1})};
    av = {-curvMetric(Tv, x{2}), curvMetric(Tv, x{1})};

    if fluxes
        % d/dxi and d/deta of the field at the u-faces and at the v-faces
        Ue = kron(b.S, a.G);
        Un = kron(b.Tg, a.Ig)+kron(b.Tb, a.Ib);
        Ve = kron(b.Ig, a.Tg)+kron(b.Ib, a.Tb);
        Vn = kron(b.G, a.S);

        % Flux of the gradient across the faces
        f.Fu = curvChainRule({Ue, Un}, xc, au);
        f.Fv = curvChainRule({Ve, Vn}, xc, av);
    end

    % Mimetic divergence along xi and along eta
    f.De = kron(b.S', a.D);
    f.Dn = kron(b.D, a.S');

    % Rows of the cell centers
    cells = false(m+1, n+1);
    cells(2:end-1, 2:end-1) = true;
    f.cells = cells(:);

    % Area of the cells, from the divergence of the position vector
    f.J = (f.De*(au{1}.*xu{1}+au{2}.*xu{2})+f.Dn*(av{1}.*xv{1}+av{2}.*xv{2}))/2;
    assert(all(isfinite(f.J(f.cells))) && all(f.J(f.cells) ~= 0), ...
           'The grid is degenerate: its Jacobian vanishes at some points.');

    f.m = m;
    f.n = n;
    f.s = sign(sum(f.J(f.cells)));
    f.a = a;
    f.b = b;
    f.xc = xc;
    f.au = au;
    f.av = av;
end

function x = mole_column(X)
% Flattens a field laid out like meshgrid, with xi running fastest
    x = reshape(X', [], 1);
end
