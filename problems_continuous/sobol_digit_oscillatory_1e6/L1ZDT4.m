function varargout = L1ZDT4(varargin)
%L1ZDT4  L1ZDT4 (n=10, m=2) test problem (heterogeneous WORK-space wrapper).
%
% INPUT SPACE (SOBOL_DIGIT_OSCILLATORY HETEROGENEITY):
%
%   x1   ∈ [0           , 161774      ]   (range: 161774      )
%   x2   ∈ [-3236.86    , 3236.86     ]   (range: 6473.72     )
%   x3   ∈ [-1.37621e+06, 1.37621e+06 ]   (range: 2.75243e+06 )
%   x4   ∈ [-3962.74    , 3962.74     ]   (range: 7925.47     )
%   x5   ∈ [-613951     , 613951      ]   (range: 1.2279e+06  )
%   x6   ∈ [-2885.85    , 2885.85     ]   (range: 5771.69     )
%   x7   ∈ [-2.19522e+06, 2.19522e+06 ]   (range: 4.39044e+06 )
%   x8   ∈ [-4.93784e+06, 4.93784e+06 ]   (range: 9.87567e+06 )
%   x9   ∈ [-1.09078e+06, 1.09078e+06 ]   (range: 2.18157e+06 )
%   x10  ∈ [-3657.79    , 3657.79     ]   (range: 7315.59     )
%
% Effective contrast ratio (max scale factor / min scale factor): 1711.052634748048
%
% Pareto information:
%   Pareto front: KNOWN (convex)
%   PF expression: f2 = 1 - sqrt(f1), f1 in [0,1]
%   Ideal point: [0 0]
%   Nadir point: [1 1]
%   Pareto set: x1 in [0,1], x_i = 0 for i = 2..n
%   (Pareto set given in the original coordinates: x = info.to_working(x_orig) gives the point of this file)
%
% Centre shift (since 1.1.0, positions of 1.2.0):
%   The centre of the box is not Pareto optimal. Working coordinates are mapped to x_orig by an increasing
%   piecewise-affine bijection that sends the fraction tk_i of the range to its midpoint; the Pareto front is
%   unchanged. tk = - 0.428995 0.772862 0.536604 0.582543 0.627620 0.549313 0.524176 0.625480 0.261000
%
% USAGE:
%   F = L1ZDT4(x)            % Evaluate objectives at point x (nD vector)
%   [lb, ub] = L1ZDT4('bounds')  % Get bounds
%   info = L1ZDT4()          % Get complete problem information
%
% Reference:
%   J. F. A. Madeira,
%   MOO_Prob_Matlab: Continuous and mixed-variable MATLAB benchmark suites for multiobjective optimization,
%   2026. Zenodo, doi:10.5281/zenodo.20783713
%
nloc = 10;
mloc = 2;
lb_orig = [0;-5;-5;-5;-5;-5;-5;-5;-5;-5];
ub_orig = [1;5;5;5;5;5;5;5;5;5];
lb_work = [0;-3236.858514217456;-1376212.828940218;-3962.737009944927;-613951.2249104488;-2885.847410739112;-2195219.217072498;-4937836.815625991;-1090784.011979179;-3657.793790055244];
ub_work = [161773.6482570954;3236.858514217456;1376212.828940218;3962.737009944927;613951.2249104488;2885.847410739112;2195219.217072498;4937836.815625991;1090784.011979179;3657.793790055244];
scale_factors = [161773.6482570954;647.3717028434911;275242.5657880435;792.5474019889855;122790.2449820898;577.1694821478225;439043.8434144995;987567.3631251982;218156.8023958357;731.5587580110489];
contrast_ratio = 1711.052634748048;
centre_knots = [NaN;0.428995;0.772862;0.536604;0.582543;0.627620;0.549313;0.524176;0.625480;0.261000];   % see centre_shift

if nargin == 0
    info.name = mfilename;
    info.problem = 'L1ZDT4';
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
    info.pf_expression = 'f2 = 1 - sqrt(f1), f1 in [0,1]';
    info.pareto_set_known = true;
    info.ps_expression = 'x1 in [0,1], x_i = 0 for i = 2..n';
    info.ideal_point = [0;0];
    info.nadir_point = [1;1];
    info.quality_indicators = {'HV','IGD','Purity','Spread'};
    info.reference_point_default = [1.1;1.1];
    info.pareto_note = 'L1ZDT4: ZDT4 functions of the linked variables y = A*x; same front as ZDT1. Ref: Deb et al. (2006).';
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
F = L1ZDT4_orig(x_orig);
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
% Embedded original problem function (verbatim; only renamed to L1ZDT4_orig)
% -------------------------------------------------------------------------
function f = L1ZDT4_orig(x)
% L1ZDT4 - Linkage L1 variant of ZDT4
%
% As described by K. Deb, A. Sinha and S. Kukkonen in "Multi-objective
% test problems, linkages, and evolutionary methodologies", GECCO'06:
% Proceedings of the 8th Annual Conference on Genetic and Evolutionary
% Computation, 1141-1148, 2006.
%
% Example T4 (ZDT4), with linkage L1.
%
% This file is part of a collection of problems developed for
% derivative-free multiobjective optimization in
% A. L. Custódio, J. F. A. Madeira, A. I. F. Vaz, and L. N. Vicente,
% Direct Multisearch for Multiobjective Optimization, 2011.
%
% Converted to MATLAB format by J. F. A. Madeira in 2025.

% Problem dimensions
%
%   Bounds: x1 in [0,1], x2 in [-5,5], x3 in [-5,5], x4 in [-5,5], x5 in [-5,5], x6 in [-5,5], x7 in [-5,5], x8 in [-5,5], x9 in [-5,5], x10 in [-5,5]
%
n = 10;  % number of variables
m = 2;   % number of objectives

% Bounds
lb = zeros(n, 1);
ub = ones(n, 1);
lb(1) = 0.0;
ub(1) = 1.0;
lb(2:n) = -5.0;
ub(2:n) = 5.0;

% Linkage matrix A (10x10)
A = [
    1.0000000   0.0000000   0.0000000   0.0000000   0.0000000   0.0000000   0.0000000   0.0000000   0.0000000   0.0000000;
    0.0000000   0.8840430  -0.2729510  -0.9938220   0.5111970  -0.0997948  -0.6597560   0.5754960   0.6756170   0.1803320;
    0.0000000  -0.4927220   0.0646786  -0.6665030  -0.9457160  -0.3345820   0.6118940   0.2810320   0.5087490  -0.0265389;
    0.0000000   0.3088610  -0.0437502  -0.3742030   0.2073590  -0.2194330   0.9141040   0.1844080   0.5205990  -0.8856500;
    0.0000000  -0.7089480  -0.3790200   0.5765780   0.0194674  -0.4702620   0.5725760   0.3512450  -0.4804770   0.2382610;
    0.0000000  -0.8273020   0.6692480   0.4944750   0.6917150  -0.1985850   0.0492812   0.9596690   0.8840860  -0.2186320;
    0.0000000  -0.7159970   0.2207720   0.6923560   0.6464530  -0.4017240   0.6154430  -0.0601957  -0.7481760  -0.2079870;
    0.0000000   0.6137320  -0.5257120  -0.9957280   0.3896330  -0.0641730   0.6621310  -0.7070480  -0.3404230   0.6062400;
    0.0000000  -0.1604460  -0.3945850  -0.1675810   0.0679849   0.4497990   0.7335050  -0.00918638  0.00446808  0.4043960;
    0.0000000   0.1627110   0.2944540  -0.5633450  -0.1149930   0.5495890  -0.7751410   0.6777260   0.6107150   0.0850755
];

% If no input, return []
if nargin == 0
    f = [];
    return;
end

% Ensure x is a column vector
x = x(:);

% Variable transformation: y = A * x
y = A * x;

% Objective functions
f1 = y(1)^2;

% g(x)
gx = 1 + 10*(n-1);
for i = 2:n
    gx = gx + (y(i)^2 - 10*cos(4*pi*y(i)));
end

% h function
h = 1 - sqrt(f1/gx);

% Second objective
f2 = gx * h;

% Output
f = [f1; f2];
end
