% Integrates a function with the mimetic quadrature weights.
%
% The weights Q, one per cell center, are the ones with which the mimetic
% divergence adds up to what goes through the two ends,
%
%   Q'*(D*v) = v(end)-v(1)   for any v given at the faces,
%
% and the weights P, one per face, do the same for the mimetic gradient:
% P'*(G*f) = f(end)-f(1). Both integrate a polynomial of degree k-1 exactly,
% and a smooth function with an error of order k:
%
%   Q'*f(cell centers)   and   P'*f(faces)   approximate the integral of f
%
% Q is zero at the two boundary points, which are not cells. Every other
% weight is positive for k = 2, 4, 6. For k = 8 one cell near each end has a
% negative weight (-1.05*dx): Q still integrates, but it is not a norm. P is
% positive for every k in 1-D.
%
% In 2-D and 3-D the weights are those of weightsQ2D, weightsP2D, weightsQ3D
% and weightsP3D (at k = 8 some of those of the faces are negative too); on
% a stretched grid, those of weightsQNonUniform and weightsPNonUniform; on a
% curved one, those of weightsQ2DCurv and weightsQ3DCurv.

clc; close all;

addpath('../mole_MATLAB');

% Domain limits
west = 0;
east = 1;

m = 40;     % Number of cells
dx = (east-west)/m;

% 1D staggered grid
xc = [west west+dx/2 : dx : east-dx/2 east]';   % Cell centers and boundaries
xf = (west : dx : east)';                        % Faces

% Function to integrate. It does not vanish at the ends of the domain
fun = @(x) exp(x).*cos(4*x);
exact = (exp(east)*(cos(4*east)+4*sin(4*east)) ...
        -exp(west)*(cos(4*west)+4*sin(4*west)))/17;

fprintf('Integral of exp(x)*cos(4*x) from %g to %g, with %d cells\n\n', ...
        west, east, m);
fprintf('                       integral              error\n');
fprintf('Exact                  %.15f\n', exact);

% The trapezoidal rule on the same points, for comparison
F = trapz(xc, fun(xc));
fprintf('Trapezoidal rule       %.15f    %.1e\n', F, abs(F-exact));

for k = [2 4 6 8]   % Order of the mimetic quadrature
    % With the weights of the cell centers
    Q = weightsQ(k, m, dx);
    F = Q'*fun(xc);
    fprintf('Weights Q, k = %d       %.15f    %.1e\n', k, F, abs(F-exact));

    % With the weights of the faces
    P = weightsP(k, m, dx);
    F = P'*fun(xf);
    fprintf('Weights P, k = %d       %.15f    %.1e\n', k, F, abs(F-exact));
end
