% Tests of the coupling of a refined grid to a coarse one: the interpolators
% interpolCoarseToFine1D and interpolFineToCoarse1D, and the Poisson problem
% on a grid with a refined block (poissonRefined2D.m, in this folder)

addpath('../mole_MATLAB')

tol = 1e-12;
% Largest magnitude, NaN if anything is: max alone skips a NaN. The checks
% below are all written as ~(... <= ...), so that a NaN fails them.
mx = @(A) full(max(abs(A(:)))+0*sum(A(:)));

% 1. The interpolators, on the smallest grid. From the coarse grid to the
%    fine one a polynomial of degree up to k+1 is reproduced to roundoff,
%    and of degree up to k-1 the other way; the second one keeps the
%    integral, Qc'*R = Qf'; and both are the identity for a ratio of 1
for k = [2 4 6 8]
    m = 2*k+1;
    for r = [1 2 4]
        P = interpolCoarseToFine1D(k, m, r);
        R = interpolFineToCoarse1D(k, m, r);
        if ~isequal(size(P), [r*m m]) || ~isequal(size(R), [m r*m])
            fprintf("Test FAILED! (size of the interpolators, k = %d)\n", k);
            return
        end

        % Cell centers of the two grids
        xc = ((1 : m)'-0.5)/m;
        xf = ((1 : r*m)'-0.5)/(r*m);
        e = 0;
        for i = 0 : k+1
            e = mx([e; P*xc.^i-xf.^i]);
        end
        for i = 0 : k-1
            e = mx([e; R*xf.^i-xc.^i]);
        end
        if ~(e <= tol)
            fprintf("Test FAILED! (exactness of the interpolators, k = %d)\n", k);
            return
        end

        Qc = weightsQ(k, m, 1);
        Qf = weightsQ(k, r*m, 1/r);
        if ~(mx(Qc(2 : end-1)'*R-Qf(2 : end-1)') <= tol)
            fprintf("Test FAILED! (integral kept, k = %d)\n", k);
            return
        end

        if r == 1 && ~(mx([P-speye(m), R-speye(m)]) <= tol)
            fprintf("Test FAILED! (identity for a ratio of 1, k = %d)\n", k);
            return
        end
    end
end

% 2. The interpolators are the ones of the C++ library, whose test15 has
%    these same entries (k = 4, 9 coarse cells, ratio 2)
P = full(interpolCoarseToFine1D(4, 9, 2));
R = full(interpolFineToCoarse1D(4, 9, 2));
e = mx([P(1, 1 : 6)-[1.6995849609375 -1.6995849609375 1.888427734375 ...
                     -1.307373046875 0.4998779296875 -0.0809326171875], ...
        P(8, 2 : 7)-[0.0093994140625 -0.0845947265625 0.845947265625 ...
                     0.281982421875 -0.0604248046875 0.0076904296875], ...
        R(1, 1 : 4)-[0.515062816706 0.331381967527 0.191245239240 ...
                     0.080742985883], ...
        R(5, 8 : 11)-[2.857469434e-05 0.520001142988 0.520001142988 ...
                      2.857469434e-05]]);
if ~(e <= 1e-11)
    fprintf("Test FAILED! (interpolators of the C++ library)\n");
    return
end

% 3. A polynomial solved exactly. The unit square is cut into three by
%    three blocks of 2k+1 coarse cells, and the middle one is refined. The
%    flux balance holds to roundoff in every solve, here and below
for k = [2 4 6 8]
    c = 2*k+1;
    a = k-1;
    u = @(x, y) (x.^a+x+1).*(y.^a-2*y+1);
    if a > 1
        f = @(x, y) a*(a-1)*(x.^(a-2).*(y.^a-2*y+1)+(x.^a+x+1).*y.^(a-2));
    else
        f = @(x, y) zeros(size(x));
    end
    for r = [2 4]
        [err, balance] = poissonRefined2D(k, [c c c], [c c c], 1/(3*c), ...
                                          [2 2], r, u, f);
        if ~(err <= 1e-9)
            fprintf("Test FAILED! (polynomial, k = %d)\n", k);
            return
        end
        if ~(balance <= 1e-11)
            fprintf("Test FAILED! (flux balance, k = %d)\n", k);
            return
        end
    end
end

% 4. The order, with blocks of 2k+1 and of twice as many coarse cells, and
%    the errors themselves: they are the ones of the C++ library too. With
%    the fine values taken from k coarse ones instead of k+2, they are
%    between 2 and 19 times as large
u = @(x, y) sin(5*x+1).*cos(4*y);
f = @(x, y) -41*sin(5*x+1).*cos(4*y);
%      r  k  error       error on the finer grid
ref = [2  2  4.6006e-3   1.2650e-3; ...
       2  4  4.2250e-6   2.6863e-7; ...
       2  6  1.5038e-8   1.5189e-10; ...
       4  2  4.5023e-3   1.2340e-3; ...
       4  4  4.5848e-6   2.6741e-7];
for i = 1 : size(ref, 1)
    r = ref(i, 1);
    k = ref(i, 2);
    c = 2*k+1;
    err = zeros(1, 2);
    for j = 1 : 2
        [err(j), balance] = poissonRefined2D(k, j*[c c c], j*[c c c], ...
                                             1/(3*j*c), [2 2], r, u, f);
        if ~(balance <= 1e-11)
            fprintf("Test FAILED! (flux balance, k = %d)\n", k);
            return
        end
    end
    if ~(log2(err(1)/err(2)) >= k-0.5)
        fprintf("Test FAILED! (order of accuracy, k = %d)\n", k);
        return
    end
    if ~(mx(err./ref(i, 3 : 4)-1) <= 0.01)
        fprintf("Test FAILED! (errors of the C++ library, k = %d)\n", k);
        return
    end
end

fprintf("Test PASSED!\n");
