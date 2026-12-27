function Q = weightsQ2DNonUniform(k, xticks, yticks)
% Returns the (m+2)(n+2) weights of the mimetic quadrature Q on a
% two-dimensional non-uniform grid: Q'*f is the integral of a scalar field
% f given at the centers
%
% Parameters:
%                k : Order of accuracy
%                xticks : Edges' ticks (x-axis)
%                yticks : Edges' ticks (y-axis)
%
% f is laid out as the fields that div2DNonUniform returns, with x running
% fastest. The weights are the products of those of weightsQNonUniform
% along each axis: for any field v given at the faces,
% Q'*(div2DNonUniform(k, xticks, yticks)*v) is the flux of v through the
% boundary, to roundoff.
%
% As in weightsQNonUniform, f must be given at the images of the cell
% centers of the uniform grid, which are not the midpoints of the edges.

    Qm = weightsQNonUniform(k, xticks);
    Qn = weightsQNonUniform(k, yticks);

    Q = kron(Qn, Qm);
end
