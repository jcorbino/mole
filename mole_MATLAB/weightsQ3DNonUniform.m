function Q = weightsQ3DNonUniform(k, xticks, yticks, zticks)
% Returns the (m+2)(n+2)(o+2) weights of the mimetic quadrature Q on a
% three-dimensional non-uniform grid: Q'*f is the integral of a scalar
% field f given at the centers
%
% Parameters:
%                k : Order of accuracy
%                xticks : Edges' ticks (x-axis)
%                yticks : Edges' ticks (y-axis)
%                zticks : Edges' ticks (z-axis)
%
% f is laid out as the fields that div3DNonUniform returns, with x running
% fastest and z slowest. The weights are the products of those of
% weightsQNonUniform along each axis: for any field v given at the faces,
% Q'*(div3DNonUniform(k, xticks, yticks, zticks)*v) is the flux of v
% through the boundary, to roundoff.
%
% As in weightsQNonUniform, f must be given at the images of the cell
% centers of the uniform grid, which are not the midpoints of the edges.

    Qm = weightsQNonUniform(k, xticks);
    Qn = weightsQNonUniform(k, yticks);
    Qo = weightsQNonUniform(k, zticks);

    Q = kron(Qo, kron(Qn, Qm));
end
