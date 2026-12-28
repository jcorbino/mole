function P = weightsP3D(k, m, dx, n, dy, o, dz, bc)
% Returns the 3mno+mn+mo+no weights of the three-dimensional mimetic
% quadrature P: P'*(u.*v) is the integral of the dot product of two vector
% fields u and v given at the faces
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
%                    grad3D). Omit (or pass 'none') for those of the
%                    standard mimetic operators.
%
% u and v are laid out as the fields that grad3D returns: the x-component
% at the (m+1)no faces normal to x, followed by the y-component at the
% m(n+1)o faces normal to y and by the z-component at the mn(o+1) faces
% normal to z, with x running fastest and z slowest in all three.
%
% A face is a node along the axis it is normal to and a cell center along
% the other two, so its weight is the product of that of weightsP along
% the first and those of weightsQ along the others. The grid needs at
% least 2k+1 cells along each axis, as div3D does. The quadrature is exact
% for the polynomials of degree k-1 in each variable.
%
% The weights of weightsP are all positive, but at k = 8 one of weightsQ
% near each end is negative, and with it those of some of the faces: P
% integrates, but it is not a norm for k = 8.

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

    % Weights of the faces and of the cell centers along each axis
    pm = weightsP(k, m, dx, bc{1});
    pn = weightsP(k, n, dy, bc{2});
    po = weightsP(k, o, dz, bc{3});
    qm = weightsQ(k, m, dx, bc{1});
    qn = weightsQ(k, n, dy, bc{2});
    qo = weightsQ(k, o, dz, bc{3});
    qm = qm(2:end-1);
    qn = qn(2:end-1);
    qo = qo(2:end-1);

    P = [kron(qo, kron(qn, pm)); kron(qo, kron(pn, qm)); ...
         kron(po, kron(qn, qm))];
end
