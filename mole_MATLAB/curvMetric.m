function v = curvMetric(F, x)
% Returns F*x, a derivative of the coordinates x of a curvilinear grid
% taken with the operator F, free of roundoff where it vanishes. Internal
% to the curvilinear mimetic operators
%
% Parameters:
%                F : Sparse operator that differentiates along a logical
%                    axis
%                x : Column vector, a physical coordinate of the points F
%                    acts on
%
% A value below the roundoff of its own computation is noise standing for
% a zero, and is returned as one. This is what keeps a Cartesian or
% otherwise axis-aligned grid free of cross terms, hence as sparse as the
% Cartesian operators, and what lets a collapsed edge show as a vanishing
% Jacobian. The noise was measured at up to 30*eps on the scale used below
% (k = 8), so the threshold leaves a wide margin.

    tol = 1024*eps;

    v = F*x;
    v(abs(v) <= tol*max(abs(x))*full(sum(abs(F), 2))) = 0;
end
