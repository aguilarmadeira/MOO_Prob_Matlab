function varargout = WFG5(varargin)
%WFG5  WFG5 (n=8, m=3) test problem (heterogeneous WORK-space wrapper).
%
% INPUT SPACE (SOBOL_DIGIT_OSCILLATORY HETEROGENEITY):
%
%   x1   ∈ [0           , 342.257     ]   (range: 342.257     )
%   x2   ∈ [0           , 2.09013e+06 ]   (range: 2.09013e+06 )
%   x3   ∈ [0           , 2107.73     ]   (range: 2107.73     )
%   x4   ∈ [0           , 7.75008e+06 ]   (range: 7.75008e+06 )
%   x5   ∈ [0           , 1.0481e+06  ]   (range: 1.0481e+06  )
%   x6   ∈ [0           , 8.47179e+06 ]   (range: 8.47179e+06 )
%   x7   ∈ [0           , 5737.18     ]   (range: 5737.18     )
%   x8   ∈ [0           , 12440.1     ]   (range: 12440.1     )
%
% Effective contrast ratio (max scale factor / min scale factor): 5661.010204855398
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
%   F = WFG5(x)            % Evaluate objectives at point x (nD vector)
%   [lb, ub] = WFG5('bounds')  % Get bounds
%   info = WFG5()          % Get complete problem information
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
ub_work = [342.2570024937273;2090128.757350861;2107.728416050261;7750081.535200838;1048101.321824003;8471787.317683121;5737.183036106128;12440.13454648578];
scale_factors = [171.1285012468636;522532.1893377153;351.2880693417102;968760.1919001047;104810.1321824004;705982.2764735934;409.7987882932949;777.5084091553611];
contrast_ratio = 5661.010204855398;

if nargin == 0
    info.name = mfilename;
    info.problem = 'WFG5';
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
    info.pareto_note = 'WFG5: Front of the WFG toolkit. Ref: Huband et al. (2006).';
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
F = WFG5_orig(x_orig);
varargout{1} = F(:);
return
end  % main wrapper function

% -------------------------------------------------------------------------
% Embedded original problem function (verbatim; only renamed to WFG5_orig)
% -------------------------------------------------------------------------
function f = WFG5_orig(z)
% WFG5 function
%
%   As described by Huband et al. in "A review of multiobjective test problems
%   and a scalable test problem toolkit", IEEE Transactions on Evolutionary 
%   Computation 10(5): 477-506, 2006.
%
%   Example WFG5.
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

% Parameters A
A = ones(M-1, 1);  % neq WFG3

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

% First level mapping - Different from WFG4, deceptive function
AA = 0.35;
BB = 0.001;
CC = 0.05;
t1 = zeros(n, 1);
for i = 1:n
    t1(i) = 1 + (abs(y(i)-AA)-BB) * ((floor(y(i)-AA+BB)*(1-CC+(AA-BB)/BB))/(AA-BB) + (floor(AA+BB-y(i))*(1-CC+(1-AA-BB)/BB))/(1-AA-BB) + 1/BB);
end

% Second level mapping - Identical to WFG4
w = ones(n, 1);
t2 = zeros(M, 1);

for i = 1:M
    if i <= M-1
        numerator = 0;
        denominator = 0;
        for j = floor((i-1)*k/(M-1))+1 : floor(i*k/(M-1))
            numerator = numerator + w(j)*t1(j);
            denominator = denominator + w(j);
        end
        t2(i) = numerator / denominator;
    else
        numerator = 0;
        denominator = 0;
        for j = k+1 : n
            numerator = numerator + w(j)*t1(j);
            denominator = denominator + w(j);
        end
        t2(i) = numerator / denominator;
    end
end

% Define objective function variables - Identical to WFG4
x = zeros(M, 1);
for i = 1:M
    if i <= M-1
        x(i) = max(t2(M), A(i))*(t2(i)-0.5)+0.5;
    else
        x(i) = t2(M);
    end
end

% Define objective function function h - Identical to WFG4
h = zeros(M, 1);

% Compute h[1]
h(1) = 1.0;
for i = 1:M-1
    h(1) = h(1) * sin(x(i)*pi2);
end

% Compute h[m] for m = 2,...,M-1
for m = 2:M-1
    h(m) = 1.0;
    for i = 1:M-m
        h(m) = h(m) * sin(x(i)*pi2);
    end
    h(m) = h(m) * cos(x(M-m+1)*pi2);
end

% Compute h[M]
h(M) = cos(x(1)*pi2);

% The objective functions - Identical to WFG4
f = zeros(M, 1);
for m = 1:M
    f(m) = x(M) + S(m)*h(m);
end

% This problem has no inequality constraints

end

