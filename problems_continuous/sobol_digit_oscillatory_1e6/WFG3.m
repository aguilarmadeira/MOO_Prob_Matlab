function varargout = WFG3(varargin)
%WFG3  WFG3 (n=8, m=3) test problem (heterogeneous WORK-space wrapper).
%
% INPUT SPACE (SOBOL_DIGIT_OSCILLATORY HETEROGENEITY):
%
%   x1   ∈ [0           , 1.71098e+06 ]   (range: 1.71098e+06 )
%   x2   ∈ [0           , 774.51      ]   (range: 774.51      )
%   x3   ∈ [0           , 4387.6      ]   (range: 4387.6      )
%   x4   ∈ [0           , 2522.32     ]   (range: 2522.32     )
%   x5   ∈ [0           , 9.81645e+06 ]   (range: 9.81645e+06 )
%   x6   ∈ [0           , 802.317     ]   (range: 802.317     )
%   x7   ∈ [0           , 8461.28     ]   (range: 8461.28     )
%   x8   ∈ [0           , 7084.57     ]   (range: 7084.57     )
%
% Effective contrast ratio (max scale factor / min scale factor): 14682.15294349567
%
% Pareto information:
%   Pareto front: KNOWN (mixed)
%   PF expression: the segment (a, 2*a, 6*(1-a)), a in [0,1]; and the surface f1 = a + d*(1+a), f2 = 2*a + d*(1-2*a), f3 = 6*(1-a) + d, a in (2/3,1], d in (0,1]
%   Ideal point: [0 0 0]
%   Nadir point: [3 2 6]
%   Pareto set: x_i = 0.35*2*i for i = 5..8, x1 to x4 arbitrary (segment); and x3 = 6, x4 = 8, a = (x1/2 + x2/4)/2 > 2/3, x5 to x8 arbitrary (surface)
%   (Pareto set given in the original coordinates: x = info.to_working(x_orig) gives the point of this file)
%
% USAGE:
%   F = WFG3(x)            % Evaluate objectives at point x (nD vector)
%   [lb, ub] = WFG3('bounds')  % Get bounds
%   info = WFG3()          % Get complete problem information
%
% Reference:
%   J. F. A. Madeira,
%   MOO_Prob_Matlab: Continuous and mixed-variable MATLAB benchmark suites for multiobjective optimization,
%   2026. Zenodo, doi:10.5281/zenodo.20783713
%
nloc = 8;
mloc = 3;
lb_orig = [0;0;0;0;0;0;0;0];
ub_orig = [2;4;6;8;10;12;14;16];
lb_work = [0;0;0;0;0;0;0;0];
ub_work = [1710980.952935845;774.5099934012458;4387.600831171276;2522.322051395782;9816447.263835095;802.3167148535015;8461.27918692337;7084.574989306806];
scale_factors = [855490.4764679227;193.6274983503114;731.2668051952126;315.2902564244727;981644.7263835095;66.85972623779179;604.3770847802407;442.7859368316754];
contrast_ratio = 14682.15294349567;

if nargin == 0
    info.name = mfilename;
    info.problem = 'WFG3';
    info.source = 'MOModels_Matlab';
    info.dimension = nloc;
    info.n = nloc; info.m = mloc;
    info.type = 'MOO';
    info.strategy = 'sobol_digit_oscillatory';
    info.kappa = 1000000;
    info.lb_orig = lb_orig; info.ub_orig = ub_orig;
    info.lb_work = lb_work; info.ub_work = ub_work;
    info.scale_factors = scale_factors;
    info.contrast_ratio = contrast_ratio;
    info.pareto_front_known = true;
    info.pf_type = 'mixed';
    info.pf_expression = 'the segment (a, 2*a, 6*(1-a)), a in [0,1]; and the surface f1 = a + d*(1+a), f2 = 2*a + d*(1-2*a), f3 = 6*(1-a) + d, a in (2/3,1], d in (0,1]';
    info.pareto_set_known = true;
    info.ps_expression = 'x_i = 0.35*2*i for i = 5..8, x1 to x4 arbitrary (segment); and x3 = 6, x4 = 8, a = (x1/2 + x2/4)/2 > 2/3, x5 to x8 arbitrary (surface)';
    info.ideal_point = [0;0;0];
    info.nadir_point = [3;2;6];
    info.quality_indicators = {'HV','IGD','Purity','Spread'};
    info.reference_point_default = [3.3;2.2;6.6];
    info.pareto_note = 'WFG3: The segment is the front of the WFG toolkit, where the distance is d = 0; the surface has d > 0 and is not dominated by it (see also Ishibuchi et al., IEEE Trans. Evol. Comput. 20(5), 2016). Ref: Huband et al. (2006).';
    info.mapping = 't=(x-lb_work)./(ub_work-lb_work); t=max(0,min(1,t)); x_orig=lb_orig+t.*(ub_orig-lb_orig)';
    info.to_original = @(x) lb_orig(:) + max(0, min(1, (x(:) - lb_work(:))./(ub_work(:) - lb_work(:)))).*(ub_orig(:) - lb_orig(:));   % x_orig of a point x of this file
    info.to_working = @(x_orig) lb_work(:) + (x_orig(:) - lb_orig(:))./(ub_orig(:) - lb_orig(:)).*(ub_work(:) - lb_work(:));   % the inverse
    varargout{1} = info;
    return
end

arg1 = varargin{1};
if isempty(arg1)
    error('Input argument is empty. Use F=f(x) or [lb,ub]=f(''bounds'').');
end
if (ischar(arg1) || (isstring(arg1) && isscalar(arg1))) && strcmpi(char(arg1),'bounds')
    varargout{1} = lb_work;
    if nargout >= 2, varargout{2} = ub_work; end
    return
end

if (ischar(arg1) || (isstring(arg1) && isscalar(arg1)))
    error('Unknown string argument ''%s''. Use ''bounds'' or call with x.', char(arg1));
end

x = arg1(:);
if numel(x) ~= nloc
    error('Input x must have 8 components.');
end
if any(isnan(x))
    error('Input x contains NaN.');
end
range = ub_work - lb_work;
range(range == 0) = 1;
t = (x - lb_work)./range;
t = max(0, min(1, t));
x_orig = lb_orig + t.*(ub_orig - lb_orig);
F = WFG3_orig(x_orig);
varargout{1} = F(:);
return
end  % main wrapper function

% -------------------------------------------------------------------------
% Embedded original problem function (verbatim; only renamed to WFG3_orig)
% -------------------------------------------------------------------------
function f = WFG3_orig(z)
% WFG3 function
%
%   As described by Huband et al. in "A review of multiobjective test problems
%   and a scalable test problem toolkit", IEEE Transactions on Evolutionary 
%   Computation 10(5): 477-506, 2006.
%
%   Example WFG3.
%
%   This file is part of a collection of problems developed for
%   derivative-free multiobjective optimization in
%   A. L. Custódio, J. F. A. Madeira, A. I. F. Vaz, and L. N. Vicente,
%   Direct Multisearch for Multiobjective Optimization, 2011.
%
%   Written by the authors in June 1, 2010.
%   Adapted to MATLAB format in November 2025.
%
% Problem characteristics:
% - Number of variables: 8
% - Number of objectives: 3
%   Bounds: x1 in [0,2], x2 in [0,4], x3 in [0,6], x4 in [0,8], x5 in [0,10], x6 in [0,12], x7 in [0,14], x8 in [0,16]
%
%
%   Input: z is a n-dimensional vector where n = k+l (k=4, l=4)
%   Output: f is a M-dimensional vector (M=3) with the function values

% Parameters
M = 3;      % number of objectives
k = 4;      % number of position-related variables
l = 4;      % number of distance-related variables
n = k + l;  % total number of variables

pi = 4*atan(1);
pi2 = 2*atan(1);

% Parameters S
S = zeros(M, 1);
for m = 1:M
    S(m) = 2*m;
end

% Parameters A - Different from WFG1 and WFG2
A = zeros(M-1, 1);
for i = 1:M-1
    if i <= 1
        A(i) = 1;
    else
        A(i) = 0;
    end
end

% Parameters zmax
zmax = zeros(n, 1);
for i = 1:n
    zmax(i) = 2*i;
end

% Transform z into [0,1] set
y = zeros(n, 1);
for i = 1:n
    y(i) = z(i)/zmax(i);
end

% First level mapping
t1 = zeros(n, 1);
for i = 1:n
    if i <= k
        t1(i) = y(i);
    else
        t1(i) = abs(y(i)-0.35)/abs(floor(0.35-y(i))+0.35);
    end
end

% Second level mapping - Same as WFG2
AA = 2;
t2 = zeros(k+l/2, 1);
for i = 1:k+l/2
    if i <= k
        t2(i) = t1(i);
    else
        sum_val = 0;
        start_idx = k + 2*(i-k) - 1;
        end_idx = k + 2*(i-k);
        num_items = end_idx - start_idx + 1;
        
        for ii = start_idx:end_idx
            inner_sum = 0;
            for jj = 0:AA-2
                % This part uses the modulo to build cyclic pairs
                idx1 = ii;
                idx2 = start_idx + mod(ii + jj - start_idx + 1, num_items);
                inner_sum = inner_sum + abs(t1(idx1) - t1(idx2));
            end
            sum_val = sum_val + (t1(ii) + inner_sum);
        end
        
        divisor = (num_items / AA) * ceil(AA/2) * (1 + 2*AA - 2*ceil(AA/2));
        t2(i) = sum_val / divisor;
    end
end

% Third level mapping - Same as WFG2
w = ones(n, 1);
t3 = zeros(M, 1);

for i = 1:M
    if i <= M-1
        numerator = 0;
        denominator = 0;
        for j = floor((i-1)*k/(M-1))+1 : floor(i*k/(M-1))
            numerator = numerator + w(j)*t2(j);
            denominator = denominator + w(j);
        end
        t3(i) = numerator / denominator;
    else
        numerator = 0;
        denominator = 0;
        for j = k+1 : k+l/2
            numerator = numerator + w(j)*t2(j);
            denominator = denominator + w(j);
        end
        t3(i) = numerator / denominator;
    end
end

% Define objective function variables
x = zeros(M, 1);
for i = 1:M
    if i <= M-1
        x(i) = max(t3(M), A(i))*(t3(i)-0.5)+0.5;
    else
        x(i) = t3(M);
    end
end

% Define objective function function h - Different from WFG1 and WFG2
h = zeros(M, 1);

% Compute h[1]
h(1) = 1.0;
for i = 1:M-1
    h(1) = h(1) * x(i);
end

% Compute h[m] for m = 2,...,M-1
for m = 2:M-1
    h(m) = 1.0;
    for i = 1:M-m
        h(m) = h(m) * x(i);
    end
    h(m) = h(m) * (1-x(M-m+1));
end

% Compute h[M]
h(M) = 1 - x(1);

% The objective functions
f = zeros(M, 1);
for m = 1:M
    f(m) = x(M) + S(m)*h(m);
end

% This problem has no inequality constraints

end

