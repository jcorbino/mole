function G = grad3DNonUniform(k, xticks, yticks, zticks)
% Returns a three-dimensional non-uniform mimetic gradient operator
%
% Parameters:
%                k : Order of accuracy
%                xticks : Cell centers' ticks (x-axis)
%                yticks : Cell centers' ticks (y-axis)
%                zticks : Cell centers' ticks (z-axis)
%                         (including the boundaries!)
%
% As in gradNonUniform, the cell centers must be the images of those of
% the uniform grid and not the midpoints of the edges, or the operator is
% of order 2 for every k.

    Gx = gradNonUniform(k, xticks);
    Gy = gradNonUniform(k, yticks);
    Gz = gradNonUniform(k, zticks);
    
    m = size(Gx, 1) - 1;
    n = size(Gy, 1) - 1;
    o = size(Gz, 1) - 1;
    
    Im = sparse(m + 2, m);
    Im(2:(m + 2) - 1, :) = speye(m, m);
    
    In = sparse(n + 2, n);
    In(2:(n + 2) - 1, :) = speye(n, n);
    
    Io = sparse(o + 2, o);
    Io(2:(o + 2) - 1, :) = speye(o, o);
    
    Sx = kron(kron(Io', In'), Gx);
    Sy = kron(kron(Io', Gy), Im');
    Sz = kron(kron(Gz, In'), Im');
    
    G = [Sx; Sy; Sz];
end
