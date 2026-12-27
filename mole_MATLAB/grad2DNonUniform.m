function G = grad2DNonUniform(k, xticks, yticks)
% Returns a two-dimensional non-uniform mimetic gradient operator
%
% Parameters:
%                k : Order of accuracy
%                xticks : Cell centers' ticks (x-axis)
%                yticks : Cell centers' ticks (y-axis)
%                         (including the boundaries!)
%
% As in gradNonUniform, the cell centers must be the images of those of
% the uniform grid and not the midpoints of the edges, or the operator is
% of order 2 for every k.

    Gx = gradNonUniform(k, xticks);
    Gy = gradNonUniform(k, yticks);
    
    m = size(Gx, 1) - 1;
    n = size(Gy, 1) - 1;
    
    Im = sparse(m + 2, m);
    In = sparse(n + 2, n);
    
    Im(2:(m+2)-1, :) = speye(m, m);
    In(2:(n+2)-1, :) = speye(n, n);
    
    Sx = kron(In', Gx);
    Sy = kron(Gy, Im');
    
    G = [Sx; Sy];
end
