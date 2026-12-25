function varargout = WFG1(varargin)
%WFG1  WFG1 (n=8, m=3) test problem (heterogeneous WORK-space wrapper).
%
% INPUT SPACE (SOBOL_OSCILLATORY HETEROGENEITY):
%
%   x1   ∈ [0           , 298578      ]   (range: 298578      )
%   x2   ∈ [0           , 2595.16     ]   (range: 2595.16     )
%   x3   ∈ [0           , 2.39423e+06 ]   (range: 2.39423e+06 )
%   x4   ∈ [0           , 7188.31     ]   (range: 7188.31     )
%   x5   ∈ [0           , 868516      ]   (range: 868516      )
%   x6   ∈ [0           , 7036.22     ]   (range: 7036.22     )
%   x7   ∈ [0           , 4.71242e+06 ]   (range: 4.71242e+06 )
%   x8   ∈ [0           , 13377.6     ]   (range: 13377.6     )
%
% Effective contrast ratio (max scale factor / min scale factor): 680.5457476716454
%
% Pareto information:
%   - This is a multiobjective problem. Optimality is defined by Pareto dominance.
%   - No analytical Pareto front is documented for this problem.
%
% USAGE:
%   F = WFG1(x)            % Evaluate objectives at point x (nD vector)
%   [lb, ub] = WFG1('bounds')  % Get bounds
%   info = WFG1()          % Get complete problem information
%
% Reference:
%   J. F. A. Madeira,
%   "Wrapper/scaling formulation for heterogeneous benchmarking in multiobjective optimization",
%   2026.
%
nloc = 8;
mloc = 3;
lb_orig = [0;0;0;0;0;0;0;0];
ub_orig = [2;4;6;8;10;12;14;16];
lb_work = [0;0;0;0;0;0;0;0];
ub_work = [298578.125;2595.15625;2394234.375;7188.3125;868515.625;7036.21875;4712421.875;13377.625];
scale_factors = [149289.0625;648.7890625;399039.0625;898.5390625;86851.5625;586.3515625;336601.5625;836.1015625];
contrast_ratio = 680.5457476716454;

if nargin == 0
    info.name = mfilename;
    info.problem = 'WFG1';
    info.source = 'MOModels_Matlab';
    info.dimension = nloc;
    info.n = nloc; info.m = mloc;
    info.type = 'MOO';
    info.strategy = 'sobol_oscillatory';
    info.kappa = 1000000;
    info.lb_orig = lb_orig; info.ub_orig = ub_orig;
    info.lb_work = lb_work; info.ub_work = ub_work;
    info.scale_factors = scale_factors;
    info.contrast_ratio = contrast_ratio;
    info.pareto_front_known = false;
    info.pf_type = 'unknown';
    info.pf_expression = '';
    info.pareto_set_known = false;
    info.ps_expression = '';
    info.ideal_point = [];
    info.nadir_point = [];
    info.quality_indicators = {'HV','IGD','Purity','Spread'};
    info.reference_point_default = [];  % No nadir known; let driver define.
    info.pareto_note = 'WFG1: PF shape defined by WFG toolkit shape functions; no simple closed-form. Ref: Huband et al. (2006).';
    info.mapping = 't=(x-lb_work)./(ub_work-lb_work); t=max(0,min(1,t)); x_orig=lb_orig+t.*(ub_orig-lb_orig)';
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
range = ub_work - lb_work;
range(range == 0) = 1;
t = (x - lb_work)./range;
t = max(0, min(1, t));
x_orig = lb_orig + t.*(ub_orig - lb_orig);
F = WFG1_orig(x_orig);
varargout{1} = F(:);
return
end  % main wrapper function

% -------------------------------------------------------------------------
% Embedded original problem function (verbatim; only renamed to WFG1_orig)
% -------------------------------------------------------------------------
function f = WFG1_orig(z)
% WFG1 function
%
%   As described by Huband et al. in "A review of multiobjective test problems
%   and a scalable test problem toolkit", IEEE Transactions on Evolutionary 
%   Computation 10(5): 477-506, 2006.
%
%   Example WFG1.
%
%   This file is part of a collection of problems developed for
%   derivative-free multiobjective optimization in
%   A. L. Custódio, J. F. A. Madeira, A. I. F. Vaz, and L. N. Vicente,
%   Direct Multisearch for Multiobjective Optimization, 2010.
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

% First level mapping
t1 = zeros(n, 1);
for i = 1:n
    if i <= k
        t1(i) = y(i);
    else
        t1(i) = abs(y(i)-0.35)/abs(floor(0.35-y(i))+0.35);
        % 0.35*zmax is not always a floating-point number, and the scaling also rounds:
        % within rounding error the variable is at its optimum. Without this, the
        % power 0.02 below turns an error of 1e-16 into 0.48.
        if abs(y(i)-0.35) <= 4*eps
            t1(i) = 0;
        end
    end
end

% Second level mapping
AA = 0.8;
BB = 0.75;
CC = 0.85;
t2 = zeros(n, 1);
for i = 1:n
    if i <= k
        t2(i) = t1(i);
    else
        % b_flat of the WFG toolkit, one branch per interval. The single formula gives
        % -1.1e-16 at t1 = 0, and the power 0.02 below then returns complex values.
        if t1(i) < BB
            t2(i) = AA*t1(i)/BB;
        elseif t1(i) <= CC
            t2(i) = AA;
        else
            t2(i) = AA + (1-AA)*(t1(i)-CC)/(1-CC);
        end
        t2(i) = min(max(t2(i), 0), 1);
    end
end

% Third level mapping
AAA = 0.02;
t3 = zeros(n, 1);
for i = 1:n
    t3(i) = t2(i)^AAA;
end

% Fourth level mapping
w = zeros(n, 1);
for i = 1:n
    w(i) = 2*i;
end

t4 = zeros(M, 1);
for i = 1:M
    if i <= M-1
        numerator = 0;
        denominator = 0;
        for j = floor((i-1)*k/(M-1))+1 : floor(i*k/(M-1))
            numerator = numerator + w(j)*t3(j);
            denominator = denominator + w(j);
        end
        t4(i) = numerator / denominator;
    else
        numerator = 0;
        denominator = 0;
        for j = k+1 : n
            numerator = numerator + w(j)*t3(j);
            denominator = denominator + w(j);
        end
        t4(i) = numerator / denominator;
    end
end

% Define objective function variables
x = zeros(M, 1);
for i = 1:M
    if i <= M-1
        x(i) = max(t4(M), A(i))*(t4(i)-0.5)+0.5;
    else
        x(i) = t4(M);
    end
end

% Define objective function function h
alpha = 1;
AAAA = 5;
h = zeros(M, 1);

% Compute h[1]
h(1) = 1.0;
for i = 1:M-1
    h(1) = h(1) * (1-cos(x(i)*pi2));
end

% Compute h[m] for m = 2,...,M-1
for m = 2:M-1
    h(m) = 1.0;
    for i = 1:M-m
        h(m) = h(m) * (1-cos(x(i)*pi2));
    end
    h(m) = h(m) * (1-sin(x(M-m+1)*pi2));
end

% Compute h[M]
h(M) = (1-x(1)-(cos(2*AAAA*pi*x(1)+pi2))/(2*AAAA*pi))^alpha;

% The objective functions
f = zeros(M, 1);
for m = 1:M
    f(m) = x(M) + S(m)*h(m);
end

% This problem has no inequality constraints

end

