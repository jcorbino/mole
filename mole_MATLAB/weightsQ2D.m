function Q = weightsQ2D(k, m, dx, n, dy, bc)
% Returns the (m+2)(n+2) weights of the two-dimensional mimetic quadrature
% Q: Q'*f is the integral of a scalar field f given at the centers
%
% Parameters:
%                k : Order of accuracy
%                m : Number of cells along x-axis
%               dx : Step size along x-axis
%                n : Number of cells along y-axis
%               dy : Step size along y-axis
%               bc : (optional) boundary-condition flag. Pass 'periodic'
%                    for the weights of the periodic operators, or one flag
%                    per axis, e.g. {'periodic', 'none'} (see div2D). Omit
%                    (or pass 'none') for those of the standard mimetic
%                    operators.
%
% f is laid out as the fields that div2D returns, with x running fastest.
% The weights are the products of those of weightsQ along each axis, so
% the boundary points have none.
%
% For any field v given at the faces, Q'*(div2D(k, m, dx, n, dy)*v) is the
% flux of v through the boundary, to roundoff. The quadrature is exact for
% the polynomials of degree k-1 in each variable.

    if nargin < 6
        bc = 'none';
    end

    % One flag per axis
    if ~iscell(bc)
        if ischar(bc) || numel(bc) < 2
            bc = {bc, bc};
        else
            bc = num2cell(bc);
        end
    end
    assert(numel(bc) == 2, 'bc needs one flag per axis');

    Qm = weightsQ(k, m, dx, bc{1});
    Qn = weightsQ(k, n, dy, bc{2});

    Q = kron(Qn, Qm);
end
