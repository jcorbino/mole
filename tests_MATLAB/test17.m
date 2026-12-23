% Tests for the grid generators (gridGen, tfi, ttm)
%
%   1. The grid has the requested size and is finite
%   2. Its four sides lie on the four boundary curves of the grid
%   3. gridGen dispatches to tfi and ttm, and rejects anything else
%   4. The grid of ttm satisfies the equations it solves, and is not folded

addpath('../mole_MATLAB')

tol = 1e-12;
m = 12; n = 9;

% The checks are written as ~(... <= tol), so that a NaN fails them

grids = {'swan', 'chevron', 'horseshoe'};
for g = 1 : numel(grids)
    for method = 1 : 2
        if method == 1
            [X, Y] = gridGen('TFI', grids{g}, m, n, false);
        else
            [X, Y] = gridGen('TTM', grids{g}, m, n, false, 50);
        end

        if ~isequal(size(X), [m n]) || ~isequal(size(Y), [m n]) || ...
           ~all(isfinite(X(:))) || ~all(isfinite(Y(:)))
            fprintf("Test FAILED! (size, %s)\n", grids{g});
            return
        end

        % The generator has just put this grid's boundary curves on the path
        worst = 0;
        for i = 1 : m
            s = (i-1)/(m-1);
            worst = max(worst, norm([X(i, 1) Y(i, 1)]-bottom(s), inf));
            worst = max(worst, norm([X(i, end) Y(i, end)]-top(s), inf));
        end
        for j = 1 : n
            s = (j-1)/(n-1);
            worst = max(worst, norm([X(1, j) Y(1, j)]-left(s), inf));
            worst = max(worst, norm([X(end, j) Y(end, j)]-right(s), inf));
        end
        if ~(worst <= tol)
            fprintf("Test FAILED! (boundary, %s)\n", grids{g});
            return
        end
    end

    % gridGen is tfi with the same arguments
    [Xt, Yt] = tfi(grids{g}, m, n);
    [X, Y] = gridGen('TFI', grids{g}, m, n, false);
    if ~isequal(X, Xt) || ~isequal(Y, Yt)
        fprintf("Test FAILED! (gridGen against tfi, %s)\n", grids{g});
        return
    end
end

% ttm solves the equations of Thompson, Thames and Mastin at the interior
% nodes. Given the iterations it needs, its grid satisfies them in their
% second-order form, and no cell of it is folded
for g = 1 : numel(grids)
    [X, Y] = ttm(grids{g}, m, n, 5000);
    i = 2 : m-1; j = 2 : n-1;
    Xe = (X(i+1, j)-X(i-1, j))/2; Ye = (Y(i+1, j)-Y(i-1, j))/2;
    Xn = (X(i, j+1)-X(i, j-1))/2; Yn = (Y(i, j+1)-Y(i, j-1))/2;
    al = Xn.^2+Yn.^2;
    be = Xe.*Xn+Ye.*Yn;
    ga = Xe.^2+Ye.^2;
    res = @(U) al.*(U(i+1, j)-2*U(i, j)+U(i-1, j)) ...
              -be.*(U(i+1, j+1)-U(i-1, j+1)-U(i+1, j-1)+U(i-1, j-1))/2 ...
              +ga.*(U(i, j+1)-2*U(i, j)+U(i, j-1));
    R = [res(X) res(Y)];
    worst = max(abs(R(:)))+0*sum(R(:));
    scale = max(al(:)+ga(:))*max(abs([X(:); Y(:)]));
    % Twice the area of each cell, from its diagonals
    A = (X(2:end, 2:end)-X(1:end-1, 1:end-1)).*(Y(1:end-1, 2:end)-Y(2:end, 1:end-1)) ...
       -(X(1:end-1, 2:end)-X(2:end, 1:end-1)).*(Y(2:end, 2:end)-Y(1:end-1, 1:end-1));
    if ~(worst <= 1e-4*scale) || ~all(A(:)*sign(sum(A(:))) > 0)
        fprintf("Test FAILED! (equations of ttm, %s)\n", grids{g});
        return
    end
end

% An unknown method or grid is an error
raised = [false false];
try
    gridGen('XYZ', 'swan', m, n, false);
catch
    raised(1) = true;
end
try
    gridGen('TFI', 'no_such_grid', m, n, false);
catch
    raised(2) = true;
end
if ~all(raised)
    fprintf("Test FAILED! (bad input is not rejected)\n");
    return
end

fprintf("Test PASSED!\n");
