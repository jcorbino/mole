% Tests for the interpolators
%
%   1. Correct dimensions, both directions
%   2. Constants are reproduced exactly (the weights sum to one)
%   3. Second-order accurate at c = 0.5, but only first-order for any other
%      coefficient -- upwinding trades that order for its numerical diffusion
%   4. The periodic interpolator wraps: its two boundary-node rows agree, it
%      never reads the boundary unknowns, and the seam takes the two weights
%      the way every other node does

addpath('../mole_MATLAB')

tol = 1e-10;

% The checks are written so that a NaN fails them

% ---- Dimensions ----
m = 10; n = 12; o = 14;
if ~isequal(size(interpol(m, 0.5)), [m+1, m+2]) || ...
   ~isequal(size(interpol2D(m, n, 0.5, 0.5)), [(m+1)*n+m*(n+1), (m+2)*(n+2)]) || ...
   ~isequal(size(interpol3D(m, n, o, 0.5, 0.5, 0.5)), ...
            [(m+1)*n*o+m*(n+1)*o+m*n*(o+1), (m+2)*(n+2)*(o+2)]) || ...
   ~isequal(size(interpolD(m, 0.5)), [m+2, m+1])   % Faces -> centres
    fprintf("Test FAILED! (dimensions)\n");
    return
end

% ---- Constants are reproduced ----
m = 20;
if ~(norm(interpol(m, 0.5)*ones(m+2, 1)-1, inf) <= tol) || ...
   ~(norm(interpol(m, 0.5, 'periodic')*ones(m+2, 1)-1, inf) <= tol)
    fprintf("Test FAILED! (constants)\n");
    return
end

% ---- Order: interpolate sin(x) from cell centres to faces on [0, 2*pi] ----
cs = [0.5 0 1];
rate = zeros(1, 3);
for j = 1 : 3
    err = zeros(1, 2);
    m = 40;
    for r = 1 : 2
        dx = 2*pi/m;
        f = [0 sin(dx/2 : dx : 2*pi-dx/2) 0]';
        err(r) = norm(interpol(m, cs(j), 'periodic')*f-sin((0:m)'*dx), inf);
        m = 2*m;
    end
    rate(j) = log2(err(1)/err(2));
end
% Second order at c = 0.5; first order otherwise: the rate must be ~1, not ~2
if ~(rate(1) >= 1.8) || ~all(rate(2:3) >= 0.9 & rate(2:3) <= 1.5)
    fprintf("Test FAILED! (order of accuracy)\n");
    return
end

% ---- The periodic interpolator wraps around the seam ----
m = 15;
I = interpol(m, 0.5, 'periodic');
% The first and the last node are the same physical point, and no boundary
% unknowns are read
if ~(norm(full(I(1, :)-I(end, :))) <= tol) || ...
   ~(norm(full(I(:, 1))) <= tol) || ~(norm(full(I(:, end))) <= tol)
    fprintf("Test FAILED! (periodic interpolator)\n");
    return
end

% With an off-centre coefficient the two weights differ, and the seam has to
% take them as every other node does: c for the cell to its left, which
% there is the last one. Between the m cells and the m distinct nodes the
% interpolator is then a circulant
c = 0.3;
I = interpol(m, c, 'periodic');
C = full(I(2:end, 2:end-1));
if ~(norm(full(I(1, :)-I(end, :))) <= tol) || ...
   ~(norm(C-circshift(C, [1 1]), 1) <= tol) || ...
   ~(abs(C(1, 1)-c) <= tol) || ~(abs(C(1, 2)-(1-c)) <= tol)
    fprintf("Test FAILED! (periodic interpolator, off-centre)\n");
    return
end

fprintf("Test PASSED!\n");
