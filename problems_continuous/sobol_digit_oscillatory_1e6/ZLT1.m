function varargout = ZLT1(varargin)
%ZLT1  ZLT1 (n=10, m=3) test problem (heterogeneous WORK-space wrapper).
%
% INPUT SPACE (SOBOL_DIGIT_OSCILLATORY HETEROGENEITY):
%
%   x1   ∈ [-378948     , 378948      ]   (range: 757897      )
%   x2   ∈ [-917150     , 917150      ]   (range: 1.8343e+06  )
%   x3   ∈ [-3.99041e+07, 3.99041e+07 ]   (range: 7.98082e+07 )
%   x4   ∈ [-515725     , 515725      ]   (range: 1.03145e+06 )
%   x5   ∈ [-2.73583e+08, 2.73583e+08 ]   (range: 5.47165e+08 )
%   x6   ∈ [-8.11822e+08, 8.11822e+08 ]   (range: 1.62364e+09 )
%   x7   ∈ [-176544     , 176544      ]   (range: 353088      )
%   x8   ∈ [-6.52281e+08, 6.52281e+08 ]   (range: 1.30456e+09 )
%   x9   ∈ [-462503     , 462503      ]   (range: 925007      )
%   x10  ∈ [-9.85819e+08, 9.85819e+08 ]   (range: 1.97164e+09 )
%
% Effective contrast ratio (max scale factor / min scale factor): 5583.988678663293
%
% Pareto information:
%   Pareto front: KNOWN (convex)
%   PF expression: x1^2 + x2^2 + x3^2 = s, with s = (f1+f2+f3-1)/3 and x_i = (1+s-f_i)/2 >= 0
%   Ideal point: [0 0 0]
%   Nadir point: [2 2 2]
%   Pareto set: x1 + x2 + x3 = 1, x1, x2, x3 >= 0, x_i = 0 for i = 4..n
%   (Pareto set given in the original coordinates: x = info.to_working(x_orig) gives the point of this file)
%
% Centre shift (since 1.1.0, positions of 1.2.0):
%   The centre of the box is not Pareto optimal. Working coordinates are mapped to x_orig by an increasing
%   piecewise-affine bijection that sends the fraction tk_i of the range to its midpoint; the Pareto front is
%   unchanged. tk = 0.739078 0.418991 0.494193 0.353465 0.442216 0.680920 0.459537 0.743588 0.582966 0.715285
%
% USAGE:
%   F = ZLT1(x)            % Evaluate objectives at point x (nD vector)
%   [lb, ub] = ZLT1('bounds')  % Get bounds
%   info = ZLT1()          % Get complete problem information
%
% Reference:
%   J. F. A. Madeira,
%   MOO_Prob_Matlab: Continuous and mixed-variable MATLAB benchmark suites for multiobjective optimization,
%   2026. Zenodo, doi:10.5281/zenodo.20783713
%
nloc = 10;
mloc = 3;
lb_orig = [-1000;-1000;-1000;-1000;-1000;-1000;-1000;-1000;-1000;-1000];
ub_orig = [1000;1000;1000;1000;1000;1000;1000;1000;1000;1000];
lb_work = [-378948.497585921;-917149.9434250229;-39904119.11809982;-515725.2877408701;-273582685.6074403;-811822299.8154194;-176543.9386485147;-652281208.3079017;-462503.3315484265;-985819354.6999333];
ub_work = [378948.497585921;917149.9434250229;39904119.11809982;515725.2877408701;273582685.6074403;811822299.8154194;176543.9386485147;652281208.3079017;462503.3315484265;985819354.6999333];
scale_factors = [378.948497585921;917.1499434250229;39904.11911809981;515.7252877408702;273582.6856074403;811822.2998154195;176.5439386485147;652281.2083079017;462.5033315484265;985819.3546999333];
contrast_ratio = 5583.988678663293;
centre_knots = [0.739078;0.418991;0.494193;0.353465;0.442216;0.680920;0.459537;0.743588;0.582966;0.715285];   % see centre_shift

if nargin == 0
    info.name = mfilename;
    info.problem = 'ZLT1';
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
    info.pf_type = 'convex';
    info.pf_expression = 'x1^2 + x2^2 + x3^2 = s, with s = (f1+f2+f3-1)/3 and x_i = (1+s-f_i)/2 >= 0';
    info.pareto_set_known = true;
    info.ps_expression = 'x1 + x2 + x3 = 1, x1, x2, x3 >= 0, x_i = 0 for i = 4..n';
    info.ideal_point = [0;0;0];
    info.nadir_point = [2;2;2];
    info.quality_indicators = {'HV','IGD','Purity','Spread'};
    info.reference_point_default = [2.2;2.2;2.2];
    info.pareto_note = 'ZLT1: Tri-objective; the Pareto set is the triangle whose vertices are the three minimisers. Ref: Huband et al. (2006).';
    info.mapping = 't=(x-lb_work)./(ub_work-lb_work); t=max(0,min(1,t)); t=centre_shift(t,centre_knots); x_orig=lb_orig+t.*(ub_orig-lb_orig)';
    info.centre_knots = centre_knots;
    info.to_original = @(x) lb_orig(:) + centre_shift(max(0, min(1, (x(:) - lb_work(:))./(ub_work(:) - lb_work(:)))), centre_knots).*(ub_orig(:) - lb_orig(:));   % x_orig of a point x of this file
    info.to_working = @(x_orig) lb_work(:) + centre_shift_inverse((x_orig(:) - lb_orig(:))./(ub_orig(:) - lb_orig(:)), centre_knots).*(ub_work(:) - lb_work(:));   % the inverse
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
    error('Input x must have 10 components.');
end
if any(isnan(x))
    error('Input x contains NaN.');
end
range = ub_work - lb_work;
range(range == 0) = 1;
t = (x - lb_work)./range;
t = max(0, min(1, t));
t = centre_shift(t, centre_knots);
x_orig = lb_orig + t.*(ub_orig - lb_orig);
F = ZLT1_orig(x_orig);
varargout{1} = F(:);
return
end  % main wrapper function

function u = centre_shift(t, tk)
% Coordinate-wise increasing piecewise-affine bijection of [0,1] with T(0) = 0, T(tk) = 1/2, T(1) = 1
% (identity where tk is NaN). It moves the optimum away from the centre and keeps the Pareto front.
u = t;
for i = 1:numel(t)
    if isnan(tk(i)), continue; end
    if t(i) <= tk(i)
        u(i) = 0.5*(t(i)/tk(i));
    else
        u(i) = 1 - 0.5*((1 - t(i))/(1 - tk(i)));
    end
end
end

function t = centre_shift_inverse(u, tk)
% Inverse of centre_shift: fraction of the original interval -> fraction of the working interval.
t = u;
for i = 1:numel(u)
    if isnan(tk(i)), continue; end
    if u(i) <= 0.5
        t(i) = 2*u(i)*tk(i);
    else
        t(i) = 1 - 2*(1 - u(i))*(1 - tk(i));
    end
end
end

% -------------------------------------------------------------------------
% Embedded original problem function (verbatim; only renamed to ZLT1_orig)
% -------------------------------------------------------------------------
function f = ZLT1_orig(x)
% ZLT1 function
%
%   As described by Huband et al. in "A review of multiobjective test problems
%   and a scalable test problem toolkit", IEEE Transactions on Evolutionary 
%   Computation 10(5): 477-506, 2006.
%
%   Example ZLT1, see the previous cited paper for the original reference.
%
%   In the above paper the number of variables was set equal to 100. 
%   We selected n=10 as default.
%
%   This file is part of a collection of problems developed for
%   derivative-free multiobjective optimization in
%   A. L. Custódio, J. F. A. Madeira, A. I. F. Vaz, and L. N. Vicente,
%   Direct Multisearch for Multiobjective Optimization, 2011.
%
%   Written by the authors in June 1, 2010.
%   Adapted to MATLAB format in November 2025.
%
%   Input: x is a n-dimensional vector, where n = 10
%
%   Problem characteristics:
%   n = 10 variables; M = 3 objectives.
%   Bounds: x1 in [-1000,1000], x2 in [-1000,1000], x3 in [-1000,1000], x4 in [-1000,1000], x5 in [-1000,1000], x6 in [-1000,1000], x7 in [-1000,1000], x8 in [-1000,1000], x9 in [-1000,1000], x10 in [-1000,1000]
%
%   Output: f is a M-dimensional vector (M=3) with the function values

% Parameters
n = 10;  % number of variables
M = 3;   % number of objective functions

% Initialize the vector of objective functions
f = zeros(M, 1);

% Calculate the M objective functions
for m = 1:M
    % Main term: (x_m - 1)^2
    f(m) = (x(m) - 1)^2;
    
    % Add the squares of all the other variables
    for i = 1:n
        if i ~= m
            f(m) = f(m) + x(i)^2;
        end
    end
end

% This problem has no inequality constraints

end

