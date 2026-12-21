function A = curvChainRule(F, x, c, rows)
% Returns the operator that differentiates a field along a Cartesian axis,
% given the operators that differentiate it along the logical axes of a
% curvilinear grid. Internal to the curvilinear mimetic operators
%
% Parameters:
%                F : Cell array {d/dxi, d/deta} or {d/dxi, d/deta, d/dzeta}
%                    of sparse operators. All of them take a field given at
%                    the same points and return its derivative at the same
%                    points
%                x : Cell array {x, y} or {x, y, z} of column vectors, the
%                    physical coordinates of the points the field is given
%                    at
%                c : Cartesian axis to differentiate along
%                    (1 = x, 2 = y, 3 = z). Or a cell array {a_x, a_y} or
%                    {a_x, a_y, a_z} of column vectors, the components of a
%                    vector given at those same points: the operator
%                    returned is then the derivative along it,
%                    a_x*d/dx + a_y*d/dy + a_z*d/dz
%             rows : (Optional) Logical mask of the rows to build; the rest
%                    are left empty. Default: all of them
%
% By the chain rule,
%
%            d/dx_c = (cof_c1*d/dxi + cof_c2*d/deta + cof_c3*d/dzeta)/J
%
% where cof_cj are the cofactors of the c-th row of the Jacobian matrix
% dx_i/dxi_j and J is its determinant.
%
% The entries of the Jacobian are not computed somewhere else and then
% interpolated here: they are F applied to x, i.e. the very operators that
% will differentiate the field, applied to the coordinates of the very
% points the field is given at. Two things follow.
%
%   - The operator returned differentiates x_c to exactly one and the other
%     coordinates to exactly zero, by algebra and not by approximation. It
%     is therefore exact for linear fields on any grid, however rough.
%
%   - The metrics inherit the order of accuracy of F, and no more than
%     that is needed: an O(h^k) error in where the points are thought to be
%     enters the derivative of the field and the metrics alike, and cancels.

    d = numel(F);
    M = size(F{1}, 1);

    if nargin < 4
        rows = true(M, 1);
    end

    % Metrics dx_i/dxi_j
    met = cell(d, d);
    for j = 1 : d
        for i = 1 : d
            met{i, j} = curvMetric(F{j}, x{i});
        end
    end

    % A direction is a combination of the axes
    if iscell(c)
        a = c;
        cs = find(cellfun(@any, a));
    else
        a = {};
        cs = c;
    end

    w = cell(1, d);
    for j = 1 : d
        w{j} = zeros(M, 1);
    end

    for c = cs
        % Cofactors of the c-th row
        cof = cell(1, d);
        if d == 2
            i = 3-c;
            cof{c} = met{i, i};
            cof{i} = -met{i, c};
        else
            i1 = mod(c, 3)+1;
            i2 = mod(c+1, 3)+1;
            for j = 1 : 3
                j1 = mod(j, 3)+1;
                j2 = mod(j+1, 3)+1;
                cof{j} = met{i1, j1}.*met{i2, j2}-met{i1, j2}.*met{i2, j1};
            end
        end

        % Determinant, expanded along that same row. Using the same metrics
        % in the numerator and the denominator is what makes
        % d(x_c)/d(x_c) = 1.
        J = zeros(M, 1);
        for j = 1 : d
            J = J+met{c, j}.*cof{j};
        end
        J = J(rows);
        assert(all(isfinite(J)) && all(J ~= 0), ...
               'The grid is degenerate: its Jacobian vanishes at some points.');

        for j = 1 : d
            v = cof{j}(rows)./J;
            if ~isempty(a)
                v = a{c}(rows).*v;
            end
            w{j}(rows) = w{j}(rows)+v;
        end
    end

    A = sparse(M, size(F{1}, 2));
    for j = 1 : d
        if any(w{j})
            A = A+spdiags(w{j}, 0, M, M)*F{j};
        end
    end
end
