function P = weightsP3DNonUniform(k, xticks, yticks, zticks, xedges, yedges, zedges)
% Returns the 3mno+mn+mo+no weights of the mimetic quadrature P on a
% three-dimensional non-uniform grid: P'*(u.*v) is the integral of the dot
% product of two vector fields u and v given at the faces
%
% Parameters:
%                k : Order of accuracy
%                xticks : Cell centers' ticks (x-axis)
%                yticks : Cell centers' ticks (y-axis)
%                zticks : Cell centers' ticks (z-axis)
%                         (including the boundaries!)
%                xedges : Edges' ticks (x-axis)
%                yedges : Edges' ticks (y-axis)
%                zedges : Edges' ticks (z-axis)
%
% u and v are laid out as the fields that grad3DNonUniform returns: the
% x-component at the (m+1)no faces normal to x, followed by the
% y-component at the m(n+1)o faces normal to y and by the z-component at
% the mn(o+1) faces normal to z, with x running fastest and z slowest in
% all three.
%
% A face is an edge along the axis it is normal to and a cell center along
% the other two, so its weight is the product of that of
% weightsPNonUniform along the first, which takes the cell centers, and
% those of weightsQNonUniform along the others, which takes the edges.
% Both sets of ticks are needed for that reason: those that
% grad3DNonUniform takes, and those that div3DNonUniform takes.

    % Weights of the edges and of the cell centers along each axis
    pm = weightsPNonUniform(k, xticks);
    pn = weightsPNonUniform(k, yticks);
    po = weightsPNonUniform(k, zticks);
    qm = weightsQNonUniform(k, xedges);
    qn = weightsQNonUniform(k, yedges);
    qo = weightsQNonUniform(k, zedges);
    qm = qm(2:end-1);
    qn = qn(2:end-1);
    qo = qo(2:end-1);

    assert(numel(pm) == numel(qm)+1 && numel(pn) == numel(qn)+1 && ...
           numel(po) == numel(qo)+1, ...
           'm cells along an axis have m+2 cell centers and m+1 edges');

    P = [kron(qo, kron(qn, pm)); kron(qo, kron(pn, qm)); ...
         kron(po, kron(qn, qm))];
end
