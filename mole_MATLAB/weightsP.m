function P = weightsP(k, m, dx, bc)
% Returns the m+1 weights of the mimetic quadrature P: P'*u is the integral
% of a field u given at the faces, and P'*(u.*v) that of the product of two
%
% Parameters:
%                k : Order of accuracy
%                m : Number of cells
%               dx : Step size
%               bc : (optional) boundary-condition flag. Pass 'periodic'
%                    (or a nonzero/true value) for the weights of the
%                    periodic gradient (see grad): dx for every face, and
%                    dx/2 for the first and the last, which are the same
%                    point. Omit (or pass 'none'/0) for those of the
%                    standard mimetic operator.
%
% The weights are the ones that make the sum of the mimetic gradient
% telescope. For any field f given at the m+2 centers,
%
%      P'*(grad(k, m, dx)*f) = f(end)-f(1)
%
% to roundoff. The quadrature is exact for polynomials of degree k-1, and
% its error is of order k. Away from the ends the weights are dx; all of
% them are positive.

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
        % Assertions (those of grad):
        assert(k >= 2, 'k >= 2');
        assert(k <= 8, 'k <= 8');
        assert(mod(k, 2) == 0, 'k % 2 = 0');
        assert(m >= 2*k, ['m >= ' num2str(2*k) ' for k = ' num2str(k)]);

        % Every face row is the same stencil, wrapped around the domain
        P = dx*[0.5; ones(m-1, 1); 0.5];
    else
        G = grad(k, m, dx);
        b = [-1; zeros(m, 1); 1]; % RHS
        P = G'\b;
    end
end
