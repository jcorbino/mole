function Q = weightsQ3D(k, m, dx, n, dy, o, dz, bc)
% Returns the (m+2)(n+2)(o+2) weights of the three-dimensional mimetic
% quadrature Q: Q'*f is the integral of a scalar field f given at the
% centers
%
% Parameters:
%                k : Order of accuracy
%                m : Number of cells along x-axis
%               dx : Step size along x-axis
%                n : Number of cells along y-axis
%               dy : Step size along y-axis
%                o : Number of cells along z-axis
%               dz : Step size along z-axis
%               bc : (optional) boundary-condition flag. Pass 'periodic'
%                    for the weights of the periodic operators, or one flag
%                    per axis, e.g. {'periodic', 'periodic', 'none'} (see
%                    div3D). Omit (or pass 'none') for those of the
%                    standard mimetic operators.
%
% f is laid out as the fields that div3D returns, with x running fastest
% and z slowest. The weights are the products of those of weightsQ along
% each axis, so the boundary points have none.
%
% For any field v given at the faces,
% Q'*(div3D(k, m, dx, n, dy, o, dz)*v) is the flux of v through the
% boundary, to roundoff. The quadrature is exact for the polynomials of
% degree k-1 in each variable.

    if nargin < 8
        bc = 'none';
    end

    % One flag per axis
    if ~iscell(bc)
        if ischar(bc) || numel(bc) < 2
            bc = {bc, bc, bc};
        else
            bc = num2cell(bc);
        end
    end
    assert(numel(bc) == 3, 'bc needs one flag per axis');

    Qm = weightsQ(k, m, dx, bc{1});
    Qn = weightsQ(k, n, dy, bc{2});
    Qo = weightsQ(k, o, dz, bc{3});

    Q = kron(Qo, kron(Qn, Qm));
end
