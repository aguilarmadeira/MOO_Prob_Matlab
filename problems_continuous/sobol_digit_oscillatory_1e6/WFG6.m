function varargout = WFG6(varargin)
%WFG6  WFG6 (n=8, m=3) test problem (heterogeneous WORK-space wrapper).
%
% INPUT SPACE (SOBOL_DIGIT_OSCILLATORY HETEROGENEITY):
%
%   x1   ∈ [0           , 1862.71     ]   (range: 1862.71     )
%   x2   ∈ [0           , 560.835     ]   (range: 560.835     )
%   x3   ∈ [0           , 4279.8      ]   (range: 4279.8      )
%   x4   ∈ [0           , 3857.29     ]   (range: 3857.29     )
%   x5   ∈ [0           , 7.68927e+06 ]   (range: 7.68927e+06 )
%   x6   ∈ [0           , 435976      ]   (range: 435976      )
%   x7   ∈ [0           , 8.54558e+06 ]   (range: 8.54558e+06 )
%   x8   ∈ [0           , 5.13135e+06 ]   (range: 5.13135e+06 )
%
% Effective contrast ratio (max scale factor / min scale factor): 5484.155493328002
%
% Pareto information:
%   Pareto front: KNOWN (concave)
%   PF expression: (f1/2)^2 + (f2/4)^2 + (f3/6)^2 = 1, f_i >= 0
%   Ideal point: [0 0 0]
%   Nadir point: [2 4 6]
%   Pareto set: x_i = 0.35*2*i for i = 5..8; x1 to x4 arbitrary
%   (Pareto set given in the original coordinates: x = info.to_working(x_orig) gives the point of this file)
%
% USAGE:
%   F = WFG6(x)            % Evaluate objectives at point x (nD vector)
%   [lb, ub] = WFG6('bounds')  % Get bounds
%   info = WFG6()          % Get complete problem information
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
ub_work = [1862.706996089576;560.8350005902779;4279.804561427633;3857.288065596615;7689265.873344465;435975.5264131108;8545582.867777688;5131353.354995284];
scale_factors = [931.3534980447878;140.2087501475695;713.3007602379389;482.1610081995768;768926.5873344465;36331.29386775923;610398.7762698348;320709.5846872053];
contrast_ratio = 5484.155493328002;

if nargin == 0
    info.name = mfilename;
    info.problem = 'WFG6';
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
    info.pf_type = 'concave';
    info.pf_expression = '(f1/2)^2 + (f2/4)^2 + (f3/6)^2 = 1, f_i >= 0';
    info.pareto_set_known = true;
    info.ps_expression = 'x_i = 0.35*2*i for i = 5..8; x1 to x4 arbitrary';
    info.ideal_point = [0;0;0];
    info.nadir_point = [2;4;6];
    info.quality_indicators = {'HV','IGD','Purity','Spread'};
    info.reference_point_default = [2.2;4.4;6.6];
    info.pareto_note = 'WFG6: Front of the WFG toolkit. Ref: Huband et al. (2006).';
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
F = WFG6_orig(x_orig);
varargout{1} = F(:);
return
end  % main wrapper function

% -------------------------------------------------------------------------
% Embedded original problem function (verbatim; only renamed to WFG6_orig)
% -------------------------------------------------------------------------
function f = WFG6_orig(z)
% WFG6 function
%
%   As described by Huband et al. in "A review of multiobjective test problems
%   and a scalable test problem toolkit", IEEE Transactions on Evolutionary 
%   Computation 10(5): 477-506, 2006.
%
%   Example WFG6.
%
%   This file is part of a collection of problems developed for
%   derivative-free multiobjective optimization in
%   A. L. Custódio, J. F. A. Madeira, A. I. F. Vaz, and L. N. Vicente,
%   Direct Multisearch for Multiobjective Optimization, 2011.
%
%   Written by the authors in June 1, 2010.
%   Adapted to MATLAB format in November 2025.
%
%   Input: z is a n-dimensional vector where n = k+l (k=4, l=4)
%
%   Problem characteristics:
%   n = 8 (k=4 position-related, l=4 distance-related); M = 3 objectives.
%   Variable z_i has bound [0, 2*i] (z_i in [0, zmax_i], zmax_i = 2*i).
%   Bounds: x1 in [0,2], x2 in [0,4], x3 in [0,6], x4 in [0,8], x5 in [0,10], x6 in [0,12], x7 in [0,14], x8 in [0,16]
%
%   Output: f is a M-dimensional vector (M=3) with the function values

% Parameters
M = 3;      % number of objectives
k = 4;      % number of position-related variables
l = 4;      % number of distance-related variables
n = k + l;  % total number of variables

% Parameters S
S = zeros(M, 1);
for m = 1:M
    S(m) = 2*m;
end

% Parameters A
A = ones(M-1, 1);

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

% Second level mapping
t2 = zeros(M, 1);

for i = 1:M
    if i <= M-1
        % For position-related variables
        k_per_group = k/(M-1);
        start_idx = floor((i-1)*k_per_group) + 1;
        end_idx = floor(i*k_per_group);
        num_vars = end_idx - start_idx + 1;
        
        sum_val = 0;
        for ii = start_idx:end_idx
            inner_sum = 0;
            for jj = 0:(k_per_group-2)
                % Index calculation with modulo for cyclic pairs
                idx1 = ii;
                idx2 = start_idx + mod(ii + jj - start_idx + 1, num_vars);
                inner_sum = inner_sum + abs(t1(idx1) - t1(idx2));
            end
            sum_val = sum_val + (t1(ii) + inner_sum);
        end
        
        divisor = (num_vars / k_per_group) * ceil(k_per_group/2) * (1 + 2*k_per_group - 2*ceil(k_per_group/2));
        t2(i) = sum_val / divisor;
    else
        % For distance-related variables
        sum_val = 0;
        for ii = k+1:n
            inner_sum = 0;
            for jj = 0:(l-2)
                % Index calculation with modulo for cyclic pairs
                idx1 = ii;
                idx2 = k + 1 + mod(ii + jj - (k+1) + 1, n-k);
                inner_sum = inner_sum + abs(t1(idx1) - t1(idx2));
            end
            sum_val = sum_val + (t1(ii) + inner_sum);
        end
        
        divisor = ((n-k) / l) * ceil(l/2) * (1 + 2*l - 2*ceil(l/2));
        t2(i) = sum_val / divisor;
    end
end

% Define objective function variables
x = zeros(M, 1);
for i = 1:M
    if i <= M-1
        x(i) = max(t2(M), A(i))*(t2(i)-0.5)+0.5;
    else
        x(i) = t2(M);
    end
end

% Define objective function h
h = zeros(M, 1);

% Compute h[1]
h(1) = 1.0;
for i = 1:M-1
    h(1) = h(1) * sin(x(i)*pi/2);
end

% Compute h[m] for m = 2,...,M-1
for m = 2:M-1
    h(m) = 1.0;
    for i = 1:M-m
        h(m) = h(m) * sin(x(i)*pi/2);
    end
    h(m) = h(m) * cos(x(M-m+1)*pi/2);
end

% Compute h[M]
h(M) = cos(x(1)*pi/2);

% The objective functions
f = zeros(M, 1);
for m = 1:M
    f(m) = x(M) + S(m)*h(m);
end

end

