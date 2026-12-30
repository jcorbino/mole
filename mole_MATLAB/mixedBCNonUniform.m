function BC = mixedBCNonUniform(k, ticks, left, coeffs_left, right, coeffs_right)
% Constructs a 1D mimetic mixed boundary conditions operator on a
% non-uniform grid
%
% Parameters:
%    k            : Order of accuracy
%    ticks        : Cell centers' ticks e.g. [0 0.5 1 3 5 7 8 9 9.5 10]
%                   (including the boundaries!)
%    left         : Type of boundary condition at the first tick ('Dirichlet', 'Neumann', 'Robin')
%    coeffs_left  : Coefficients for that boundary condition (a, b for Robin, otherwise coeff. for Dirichlet or Neumann)
%    right        : Type of boundary condition at the last tick ('Dirichlet', 'Neumann', 'Robin')
%    coeffs_right : Coefficients for that boundary condition (a, b for Robin, otherwise coeff. for Dirichlet or Neumann)
%
% The ticks are those that gradNonUniform takes. The operator goes with the
% Laplacian divNonUniform(k, edges)*gradNonUniform(k, ticks) as mixedBC goes
% with lap. The derivative is the one along the outward normal.
%
% The ticks may also decrease: the first one, which takes the "left"
% condition, is then the right end of the axis.

    m = numel(ticks)-2;

    % The outward normal points along x at the last tick, and against it at
    % the first one; the other way round if the ticks decrease
    s = sign(ticks(end)-ticks(1));

    A = sparse(m+2, m+2);
    B = sparse(m+2, m+1);

    switch left
        case 'Dirichlet'
            A(1, 1) = coeffs_left;
        case 'Neumann'
            B(1, 1) = -s*coeffs_left;
        case 'Robin'
            A(1, 1) = coeffs_left(1);
            B(1, 1) = -s*coeffs_left(2);
        otherwise
            error('Unknown boundary condition type');
    end

    switch right
        case 'Dirichlet'
            A(end, end) = coeffs_right;
        case 'Neumann'
            B(end, end) = s*coeffs_right;
        case 'Robin'
            A(end, end) = coeffs_right(1);
            B(end, end) = s*coeffs_right(2);
        otherwise
            error('Unknown boundary condition type');
    end

    BC = A + B*gradNonUniform(k, ticks);
end
