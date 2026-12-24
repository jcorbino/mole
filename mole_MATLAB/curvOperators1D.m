function s = curvOperators1D(k, m)
% Returns the one-dimensional operators that the curvilinear mimetic
% operators are assembled from, for one logical axis with m cells and unit
% step. Internal to the curvilinear mimetic operators
%
% Parameters:
%                k : Order of accuracy
%                m : Number of cells along the axis
%
% The axis carries m+1 nodes and m+2 centers: the m cell centers plus the
% two boundary points. Every operator below is of order k.
%
% Returns a struct with fields:
%
%                S : m by (m+2). Keeps the m cell centers out of the m+2
%                    centers; S' puts them back, leaving the two boundary
%                    rows empty
%
%   Along the axis a face is staggered on -- the operators of a Cartesian
%   grid:
%                D : (m+2) by (m+1). Mimetic divergence, nodes to centers
%                G : (m+1) by (m+2). Mimetic gradient, centers to nodes
%
%   Along the other axes, for the divergence. Its operand is known at the
%   m cell centers of such an axis and has no boundary values there:
%               Td : (m+2) by m. Derivative at the cell centers
%               Id : (m+2) by (m+1). Interpolation from the nodes to the
%                    cell centers
%
%   Along the other axes, for the gradient. Its operand is known at the
%   m+2 centers:
%               Tg : m by (m+2). Derivative at the cell centers: the
%                    mimetic gradient, interpolated from the nodes back to
%                    the cell centers. It reads the two boundary values
%               Tb : m by (m+2). Derivative at the cell centers from the
%                    cell centers alone, of order k+2
%               Tc : 2 by (m+2). Derivative at the two boundary points from
%                    the cell centers alone
%               Ig : (m+1) by (m+2). Interpolation from the centers to the
%                    nodes, the columns of the cell centers
%               Ib : (m+1) by (m+2). The same, the two columns of the
%                    boundary values. Ig+Ib is the whole interpolation
%
%   A derivative across the grid lines of a scalar, d/deta on the u-faces
%   say, is then kron(Tg, Ig) + kron(Tb, Ib). On a line of cell centers the
%   two ends of the line are boundary values, and Tg uses them: a
%   derivative that ignored them would leave the boundary condition unseen
%   by this term. On a line of boundary values the two ends are corners,
%   and Tb leaves them out, so that the gradient never reads a corner, just
%   as grad2D and grad3D never do. Tc is that same derivative at the
%   corners themselves, for the rows that a boundary operator gives them
%   (see neumann2DCurv).
%
%   Next to the boundary the rows of G are one-sided, and there the
%   interpolation Ig+Ib is not the usual one: it is the one that mirrors G,
%   in that G*f = (Ig+Ib)*f' for every polynomial f that fits the stencil
%   of the row, beyond the degree for which either of them is exact. The
%   truncation errors of d/dxi and of the interpolated d/deta then combine,
%   through the chain rule, into the error that this row of G makes on a
%   Cartesian grid, applied to df/dx itself. With the usual interpolation
%   they are unrelated: the gradient is less accurate at the faces next to
%   the boundary and, where the grid is turned away from the axes, D*G
%   picks up an eigenvalue with positive real part there. Tb is two orders
%   higher for the same reason: it acts on the boundary face alone, where
%   its error would otherwise be the only one that is not mirrored.

    % Cell centers out of the centers
    s.S = sparse(1:m, 2:m+1, 1, m, m+2);

    s.D = div(k, m, 1);
    s.G = grad(k, m, 1);

    % Collocated derivative on the m cell centers
    N = nodal(k, m, 1);
    % Interpolation from the nodes to the centers
    I = interpolFacesToCentersG1D(k, m);

    s.Td = s.S'*N;
    s.Id = s.S'*s.S*I;

    s.Tg = s.S*I*s.G;
    s.Tb = nodal(k+2, m, 1)*s.S;

    % Derivative at the two ends from the k+1 cell centers next to them
    w = mole_end(k);
    s.Tc = sparse([ones(1, k+1) 2*ones(1, k+1)], ...
                  [2:k+2 m+1:-1:m+1-k], [w -w], 2, m+2);

    % Interpolation from the centers to the nodes, mirroring G wherever G
    % is one-sided
    I = interpolCentersToFacesD1D(k, m);
    centers = [0, 0.5 : 1 : m-0.5, m];
    for i = find(sum(s.G ~= 0, 2) > k)'
        j = find(s.G(i, :));
        I(i, :) = 0;
        I(i, j) = mole_mirror(centers(j)-(i-1), full(s.G(i, j)));
    end
    s.Ib = I*sparse([1 m+2], [1 m+2], 1, m+2, m+2);
    s.Ig = I-s.Ib;
end

function w = mole_end(q)
% Returns the weights of the derivative at the origin from the q+1 points
% 1/2, 3/2, ..., q+1/2: the derivatives there of their Lagrange polynomials
    x = (1 : q+1)-0.5;
    w = zeros(1, q+1);
    for j = 1 : q+1
        for l = [1:j-1 j+1:q+1]
            t = 1/(x(j)-x(l));
            for r = [1:j-1 j+1:q+1]
                if r ~= l
                    t = t*(-x(r))/(x(j)-x(r));
                end
            end
            w(j) = w(j)+t;
        end
    end
end

function w = mole_mirror(x, g)
% Returns the weights w of the interpolation to the origin from the points
% x that mirrors the derivative there with weights g on those same points:
% w*p'(x') = g*p(x') for every polynomial p of degree up to numel(x). So w
% applied to a function is g applied to the integral of its interpolating
% polynomial, which a six-point Gauss rule integrates exactly
    q = numel(x);
    assert(q <= 12, 'Stencil too wide');

    t = [0.2386191860831969 0.6612093864662645 0.9324695142031521];
    t = (1+[-fliplr(t) t])/2;
    c = [0.4679139345726910 0.3607615730481386 0.1713244923791704];
    c = [fliplr(c) c]/2;

    w = zeros(1, q);
    for j = 1 : q
        others = x([1:j-1 j+1:q]);
        for i = 1 : q
            % Integral from 0 to x(i) of the j-th Lagrange polynomial
            l = ones(1, 6);
            for r = 1 : q-1
                l = l.*(x(i)*t-others(r))/(x(j)-others(r));
            end
            w(j) = w(j)+g(i)*x(i)*sum(c.*l);
        end
    end
end
