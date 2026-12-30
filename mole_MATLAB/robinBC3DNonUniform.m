function BC = robinBC3DNonUniform(k, xticks, yticks, zticks, a, b)
% Returns a three-dimensional mimetic boundary operator that imposes a
% boundary condition of Robin's type on a non-uniform grid
%
% Parameters:
%                k : Order of accuracy
%                xticks : Cell centers' ticks (x-axis)
%                yticks : Cell centers' ticks (y-axis)
%                zticks : Cell centers' ticks (z-axis)
%                         (including the boundaries!)
%                a : Dirichlet Coefficient
%                b : Neumann Coefficient
%
% The ticks are those that grad3DNonUniform takes. As in robinBC3D, the
% edges and the corners belong to the front and back sides first, and to
% the bottom and top sides next.

    % 1-D boundary operators
    Bm = robinBCNonUniform(k, xticks, a, b);
    Bn = robinBCNonUniform(k, yticks, a, b);
    Bo = robinBCNonUniform(k, zticks, a, b);

    Im = speye(size(Bm, 1));

    In = speye(size(Bn, 1));

    Io = speye(size(Bo, 1));
    Io(1, 1) = 0;
    Io(end, end) = 0;

    In2 = In;
    In2(1, 1) = 0;
    In2(end, end) = 0;

    BC1 = kron(kron(Io, In2), Bm);
    BC2 = kron(kron(Io, Bn), Im);
    BC3 = kron(kron(Bo, In), Im);

    BC = BC1 + BC2 + BC3;
end
