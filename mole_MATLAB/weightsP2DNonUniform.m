function P = weightsP2DNonUniform(k, xticks, yticks, xedges, yedges)
% Returns the 2mn+m+n weights of the mimetic quadrature P on a
% two-dimensional non-uniform grid: P'*(u.*v) is the integral of the dot
% product of two vector fields u and v given at the faces
%
% Parameters:
%                k : Order of accuracy
%                xticks : Cell centers' ticks (x-axis)
%                yticks : Cell centers' ticks (y-axis)
%                         (including the boundaries!)
%                xedges : Edges' ticks (x-axis)
%                yedges : Edges' ticks (y-axis)
%
% u and v are laid out as the fields that grad2DNonUniform returns: the
% x-component at the (m+1)n vertical faces, followed by the y-component at
% the m(n+1) horizontal faces, with x running fastest in both.
%
% A face is an edge along the axis it is normal to and a cell center along
% the other one, so its weight is the product of that of
% weightsPNonUniform along the first, which takes the cell centers, and
% that of weightsQNonUniform along the second, which takes the edges. Both
% sets of ticks are needed for that reason: those that grad2DNonUniform
% takes, and those that div2DNonUniform takes.

    % Weights of the edges and of the cell centers along each axis
    pm = weightsPNonUniform(k, xticks);
    pn = weightsPNonUniform(k, yticks);
    qm = weightsQNonUniform(k, xedges);
    qn = weightsQNonUniform(k, yedges);
    qm = qm(2:end-1);
    qn = qn(2:end-1);

    assert(numel(pm) == numel(qm)+1 && numel(pn) == numel(qn)+1, ...
           'm cells along an axis have m+2 cell centers and m+1 edges');

    P = [kron(qn, pm); kron(pn, qm)];
end
