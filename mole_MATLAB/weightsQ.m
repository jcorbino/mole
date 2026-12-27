function Q = weightsQ(k, m, dx, bc)
% Returns the m+2 weights of the mimetic quadrature Q: Q'*f is the integral
% of a scalar field f given at the centers
%
% Parameters:
%                k : Order of accuracy
%                m : Number of cells
%               dx : Step size
%               bc : (optional) boundary-condition flag. Pass 'periodic'
%                    (or a nonzero/true value) for the weights of the
%                    periodic divergence (see div): dx for every cell. Omit
%                    (or pass 'none'/0) for those of the standard mimetic
%                    operator.
%
% The centers are the m cell centers and the two boundary points, as in
% [a a+dx/2 : dx : b-dx/2 b]. The two boundary points hold no cell, and
% their weight is zero.
%
% The weights of the cells are the ones that make the sum of the mimetic
% divergence telescope. For any field v given at the m+1 faces,
%
%      Q'*(div(k, m, dx)*v) = v(end)-v(1)
%
% to roundoff: what the cells gain is what crosses the two ends. The
% quadrature is exact for polynomials of degree k-1, and its error is of
% order k.
%
% Away from the ends the weights are dx. Near them they are not, and at
% k = 8 one of them is negative (-1.05*dx, at the fourth cell from each
% end): Q integrates, but it is not a norm for k = 8.

    if nargin < 4
        bc = 'none';
    end

    if ischar(bc) || isa(bc, 'string')
        assert(any(strcmpi(bc, {'periodic', 'none'})), ...
               'bc must be ''periodic'' or ''none''');
        is_periodic = strcmpi(bc, 'periodic');
    else
        is_periodic = ~isempty(bc) && all(logical(bc));
    end

    if is_periodic
        % Assertions (those of div):
        assert(k >= 2, 'k >= 2');
        assert(k <= 8, 'k <= 8');
        assert(mod(k, 2) == 0, 'k % 2 = 0');
        assert(m >= 2*k+1, ['m >= ' num2str(2*k+1) ' for k = ' num2str(k)]);

        % Every cell row is the same stencil, wrapped around the domain
        Q = [0; dx*ones(m, 1); 0];
    else
        D = div(k, m, dx);
        b = [-1; zeros(m-1, 1); 1]; % RHS
        Q = [0; D(2:end-1, :)'\b; 0];
    end
end
