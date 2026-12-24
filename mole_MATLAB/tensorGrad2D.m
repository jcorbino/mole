function KG = tensorGrad2D(K, G, rowsGx)
% Returns a two-dimensional flux operator
%
% Parameters:
%                K : Tensor (e.g. diffusion tensor): a cell array {Kxx, Kyy}
%                    with one value per face, or a 2 by 2 matrix
%                G : 2D mimetic gradient operator
%           rowsGx : (Optional) Number of rows of the x-block of G, which is
%                    (m+1)*n for a m by n grid. Needed only when it cannot
%                    be worked out: K is a matrix and G is periodic or
%                    curvilinear

    if nargin < 3
        if iscell(K)
            % One coefficient per face
            rowsGx = numel(K{1});
        else
            % The second column of the standard gradients belongs to a
            % boundary node next to a corner, which only the first row of
            % the y-block reads
            rowsGx = find(G(:, 2), 1)-1;
            % Other gradients may read it earlier. The gradient of a m by n
            % grid has (m+1)*n and m*(n+1) rows and (m+2)*(n+2) columns:
            % reject a split that does not fit those sizes
            if isscalar(rowsGx)
                d = 2*rowsGx-size(G, 1);  % n-m
                m = (sqrt((d+1)^2+4*(rowsGx-d))-d-1)/2;
                if m ~= round(m) || m < 1 || (m+2)*(m+d+2) ~= size(G, 2)
                    rowsGx = [];
                end
            end
        end
    end
    assert(isscalar(rowsGx) && rowsGx > 0 && rowsGx < size(G, 1), ...
        'Cannot tell the x-block of G from its y-block: pass rowsGx');
    rowsGy = size(G, 1)-rowsGx;
    
    Gx = G(1:rowsGx, :);
    Gy = G(rowsGx+1:end, :);
    
    if iscell(K)
        assert(numel(K{2}) == rowsGy, ...
            'K{1} and K{2} must have one value per face of G');
        Kxx = spdiags(K{1}(:), 0, rowsGx, rowsGx);
        Kyy = spdiags(K{2}(:), 0, rowsGy, rowsGy);
        %Kxy = spdiags(K{3}(:), 0, rowsGy, rowsGy);
        %Kyx = spdiags(K{4}(:), 0, rowsGx, rowsGx);
    else
        Kxx = K(1, 1);
        Kyy = K(2, 2);
        %Kxy = K(1, 2);
        %Kyx = K(2, 1);
    end
    
    % The following line and the ones for Kxy and Kyx above are commented 
    % because Gx and Gy will have incompatible sizes unless m == n 
    % OR if G is a nodal operator.
    %KG = [Kxx*Gx + Kxy*Gy; Kyx*Gx + Kyy*Gy];
    KG = [Kxx*Gx; Kyy*Gy];
end