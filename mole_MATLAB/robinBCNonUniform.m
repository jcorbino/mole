function BC = robinBCNonUniform(k, ticks, a, b)
% Returns a m+2 by m+2 one-dimensional mimetic boundary operator that
% imposes a boundary condition of Robin's type on a non-uniform grid
%
% Parameters:
%                k : Order of accuracy
%                ticks : Cell centers' ticks e.g. [0 0.5 1 3 5 7 8 9 9.5 10]
%                        (including the boundaries!)
%                a : Dirichlet Coefficient
%                b : Neumann Coefficient
%
% The ticks are those that gradNonUniform takes. The operator goes with the
% Laplacian divNonUniform(k, edges)*gradNonUniform(k, ticks) as robinBC goes
% with lap: it imposes a*u + b*du/dn at the two boundaries, n being the
% outward normal.
%
% The ticks may also decrease. The first one is then the right end of the
% axis, and the condition is the same one.

    m = numel(ticks)-2;

    A = sparse(m+2, m+2);
    A(1, 1) = a;
    A(end, end) = a;

    % The outward normal points along x at the last tick, and against it at
    % the first one; the other way round if the ticks decrease
    b = b*sign(ticks(end)-ticks(1));

    B = sparse(m+2, m+1);
    B(1, 1) = -b;
    B(end, end) = b;

    BC = A + B*gradNonUniform(k, ticks);
end
