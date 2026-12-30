function BC = mixedBC2DNonUniform(k, xticks, yticks, left, coeffs_left, right, coeffs_right, bottom, coeffs_bottom, top, coeffs_top)
% Constructs a 2D mimetic mixed boundary conditions operator on a
% non-uniform grid
%
% Parameters:
%    k             : Order of accuracy
%    xticks        : Cell centers' ticks (x-axis)
%    yticks        : Cell centers' ticks (y-axis)
%                    (including the boundaries!)
%    left          : Type of boundary condition at the first x-tick ('Dirichlet', 'Neumann', 'Robin')
%    coeffs_left   : Coefficients for that boundary condition (a, b for Robin, otherwise coeff. for Dirichlet or Neumann)
%    right         : Type of boundary condition at the last x-tick ('Dirichlet', 'Neumann', 'Robin')
%    coeffs_right  : Coefficients for that boundary condition (a, b for Robin, otherwise coeff. for Dirichlet or Neumann)
%    bottom        : Type of boundary condition at the first y-tick ('Dirichlet', 'Neumann', 'Robin')
%    coeffs_bottom : Coefficients for that boundary condition (a, b for Robin, otherwise coeff. for Dirichlet or Neumann)
%    top           : Type of boundary condition at the last y-tick ('Dirichlet', 'Neumann', 'Robin')
%    coeffs_top    : Coefficients for that boundary condition (a, b for Robin, otherwise coeff. for Dirichlet or Neumann)
%
% The ticks are those that grad2DNonUniform takes. As in mixedBC2D, the
% four corners belong to the bottom and top sides.

    % 1-D boundary operators
    Bm = mixedBCNonUniform(k, xticks, left, coeffs_left, right, coeffs_right);
    Bn = mixedBCNonUniform(k, yticks, bottom, coeffs_bottom, top, coeffs_top);

    Im = speye(size(Bm, 1));

    In = speye(size(Bn, 1));
    In(1, 1) = 0;
    In(end, end) = 0;

    BC1 = kron(In, Bm);
    BC2 = kron(Bn, Im);

    BC = BC1 + BC2;
end
