function P = weightsP2D(k, m, dx, n, dy, bc)
% Returns the 2mn+m+n weights of the two-dimensional mimetic quadrature P:
% P'*(u.*v) is the integral of the dot product of two vector fields u and
% v given at the faces
%
% Parameters:
%                k : Order of accuracy
%                m : Number of cells along x-axis
%               dx : Step size along x-axis
%                n : Number of cells along y-axis
%               dy : Step size along y-axis
%               bc : (optional) boundary-condition flag. Pass 'periodic'
%                    for the weights of the periodic operators, or one flag
%                    per axis, e.g. {'periodic', 'none'} (see grad2D). Omit
%                    (or pass 'none') for those of the standard mimetic
%                    operators.
%
% u and v are laid out as the fields that grad2D returns: the x-component
% at the (m+1)n vertical faces, followed by the y-component at the m(n+1)
% horizontal faces, with x running fastest in both.
%
% A face is a node along the axis it is normal to and a cell center along
% the other one, so its weight is the product of that of weightsP along
% the first and that of weightsQ along the second. The grid needs at least
% 2k+1 cells along each axis, as div2D does. The quadrature is exact for
% the polynomials of degree k-1 in each variable.
%
% The weights of weightsP are all positive, but at k = 8 one of weightsQ
% near each end is negative, and with it those of some of the faces: P
% integrates, but it is not a norm for k = 8.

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

    % Weights of the faces and of the cell centers along each axis
    pm = weightsP(k, m, dx, bc{1});
    pn = weightsP(k, n, dy, bc{2});
    qm = weightsQ(k, m, dx, bc{1});
    qn = weightsQ(k, n, dy, bc{2});
    qm = qm(2:end-1);
    qn = qn(2:end-1);

    P = [kron(qn, pm); kron(pn, qm)];
end
