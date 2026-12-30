function BC = robinBC2DNonUniform(k, xticks, yticks, a, b)
% Returns a two-dimensional mimetic boundary operator that imposes a
% boundary condition of Robin's type on a non-uniform grid
%
% Parameters:
%                k : Order of accuracy
%                xticks : Cell centers' ticks (x-axis)
%                yticks : Cell centers' ticks (y-axis)
%                         (including the boundaries!)
%                a : Dirichlet Coefficient
%                b : Neumann Coefficient
%
% The ticks are those that grad2DNonUniform takes. As in robinBC2D, the
% four corners belong to the bottom and top sides.

    % 1-D boundary operators
    Bm = robinBCNonUniform(k, xticks, a, b);
    Bn = robinBCNonUniform(k, yticks, a, b);

    Im = speye(size(Bm, 1));

    In = speye(size(Bn, 1));
    In(1, 1) = 0;
    In(end, end) = 0;

    BC1 = kron(In, Bm);
    BC2 = kron(Bn, Im);

    BC = BC1 + BC2;
end
