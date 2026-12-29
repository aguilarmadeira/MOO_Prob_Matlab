function varargout = WFG1(varargin)
%WFG1  WFG1 (n=8, m=3) test problem (heterogeneous WORK-space wrapper).
%
% INPUT SPACE (SOBOL_DIGIT_OSCILLATORY HETEROGENEITY):
%
%   x1   ∈ [0           , 1.0136e+06  ]   (range: 1.0136e+06  )
%   x2   ∈ [0           , 570832      ]   (range: 570832      )
%   x3   ∈ [0           , 4.6963e+06  ]   (range: 4.6963e+06  )
%   x4   ∈ [0           , 3429.96     ]   (range: 3429.96     )
%   x5   ∈ [0           , 7.24828e+06 ]   (range: 7.24828e+06 )
%   x6   ∈ [0           , 1355.63     ]   (range: 1355.63     )
%   x7   ∈ [0           , 1.31636e+07 ]   (range: 1.31636e+07 )
%   x8   ∈ [0           , 5353.88     ]   (range: 5353.88     )
%
% Effective contrast ratio (max scale factor / min scale factor): 8323.137189678515
%
% Pareto information:
%   Pareto front: KNOWN (mixed)
%   PF expression: f1 = 2*(1-cos(a*pi/2))*(1-cos(b*pi/2)), f2 = 4*(1-cos(a*pi/2))*(1-sin(b*pi/2)), f3 = 6*(1-a-cos(10*pi*a+pi/2)/(10*pi)), a, b in [0,1]
%   Ideal point: [0 0 0]
%   Nadir point: [2 4 6]
%   Pareto set: x_i = 0.35*2*i for i = 5..8; x1 to x4 arbitrary
%   (Pareto set given in the original coordinates: x = info.to_working(x_orig) gives the point of this file)
%
% USAGE:
%   F = WFG1(x)            % Evaluate objectives at point x (nD vector)
%   [lb, ub] = WFG1('bounds')  % Get bounds
%   info = WFG1()          % Get complete problem information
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
ub_work = [1013602.180045693;570831.7273996132;4696295.291052431;3429.963254085972;7248277.266903744;1355.62972221208;13163607.51577307;5353.878574377588];
scale_factors = [506801.0900228464;142707.9318499033;782715.8818420719;428.7454067607464;724827.7266903744;112.9691435176734;940257.6796980767;334.6174108985992];
contrast_ratio = 8323.137189678515;

if nargin == 0
    info.name = mfilename;
    info.problem = 'WFG1';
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
    info.pf_expression = 'f1 = 2*(1-cos(a*pi/2))*(1-cos(b*pi/2)), f2 = 4*(1-cos(a*pi/2))*(1-sin(b*pi/2)), f3 = 6*(1-a-cos(10*pi*a+pi/2)/(10*pi)), a, b in [0,1]';
    info.pareto_set_known = true;
    info.ps_expression = 'x_i = 0.35*2*i for i = 5..8; x1 to x4 arbitrary';
    info.ideal_point = [0;0;0];
    info.nadir_point = [2;4;6];
    info.quality_indicators = {'HV','IGD','Purity','Spread'};
    info.reference_point_default = [2.2;4.4;6.6];
    info.pareto_note = 'WFG1: Front of the WFG toolkit. Ref: Huband et al. (2006). The value 0.35 is recognised with a tolerance of a few units in the last place.';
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

