function BC = mixedBC3DNonUniform(k, xticks, yticks, zticks, left, coeffs_left, right, coeffs_right, bottom, coeffs_bottom, top, coeffs_top, front, coeffs_front, back, coeffs_back)
% Constructs a 3D mimetic mixed boundary conditions operator on a
% non-uniform grid
%
% Parameters:
%    k               : Order of accuracy
%    xticks          : Cell centers' ticks (x-axis)
%    yticks          : Cell centers' ticks (y-axis)
%    zticks          : Cell centers' ticks (z-axis)
%                      (including the boundaries!)
%    left            : Type of boundary condition at the first x-tick ('Dirichlet', 'Neumann', 'Robin')
%    coeffs_left     : Coefficients for that boundary condition (a, b for Robin, otherwise coeff. for Dirichlet or Neumann)
%    right           : Type of boundary condition at the last x-tick ('Dirichlet', 'Neumann', 'Robin')
%    coeffs_right    : Coefficients for that boundary condition (a, b for Robin, otherwise coeff. for Dirichlet or Neumann)
%    bottom          : Type of boundary condition at the first y-tick ('Dirichlet', 'Neumann', 'Robin')
%    coeffs_bottom   : Coefficients for that boundary condition (a, b for Robin, otherwise coeff. for Dirichlet or Neumann)
%    top             : Type of boundary condition at the last y-tick ('Dirichlet', 'Neumann', 'Robin')
%    coeffs_top      : Coefficients for that boundary condition (a, b for Robin, otherwise coeff. for Dirichlet or Neumann)
%    front           : Type of boundary condition at the first z-tick ('Dirichlet', 'Neumann', 'Robin')
%    coeffs_front    : Coefficients for that boundary condition (a, b for Robin, otherwise coeff. for Dirichlet or Neumann)
%    back            : Type of boundary condition at the last z-tick ('Dirichlet', 'Neumann', 'Robin')
%    coeffs_back     : Coefficients for that boundary condition (a, b for Robin, otherwise coeff. for Dirichlet or Neumann)
%
% The ticks are those that grad3DNonUniform takes. As in mixedBC3D, the
% edges and the corners belong to the front and back sides first, and to
% the bottom and top sides next.

    % 1-D boundary operators
    Bm = mixedBCNonUniform(k, xticks, left, coeffs_left, right, coeffs_right);
    Bn = mixedBCNonUniform(k, yticks, bottom, coeffs_bottom, top, coeffs_top);
    Bo = mixedBCNonUniform(k, zticks, front, coeffs_front, back, coeffs_back);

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
