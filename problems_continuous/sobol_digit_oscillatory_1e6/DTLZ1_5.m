function varargout = DTLZ1_5(varargin)
%DTLZ1_5  DTLZ1_5 (n=7, m=5) test problem (heterogeneous WORK-space wrapper).
%
% INPUT SPACE (SOBOL_DIGIT_OSCILLATORY HETEROGENEITY):
%
%   x1   ∈ [0           , 670.18      ]   (range: 670.18      )
%   x2   ∈ [0           , 488.601     ]   (range: 488.601     )
%   x3   ∈ [0           , 980867      ]   (range: 980867      )
%   x4   ∈ [0           , 174.913     ]   (range: 174.913     )
%   x5   ∈ [0           , 515.538     ]   (range: 515.538     )
%   x6   ∈ [0           , 330052      ]   (range: 330052      )
%   x7   ∈ [0           , 827.229     ]   (range: 827.229     )
%
% Effective contrast ratio (max scale factor / min scale factor): 5607.730497876561
%
% Pareto information:
%   Pareto front: KNOWN (simplex)
%   PF expression: sum(f_i) = 0.5, f_i >= 0 (simplex in R^5)
%   Ideal point: [0 0 0 0 0]
%   Nadir point: [0.5 0.5 0.5 0.5 0.5]
%   Pareto set: x_i = 0.5 for i = m..n
%   (Pareto set given in the original coordinates: x = info.to_working(x_orig) gives the point of this file)
%
% Centre shift (since 1.1.0, positions of 1.2.0):
%   The centre of the box is not Pareto optimal. Working coordinates are mapped to x_orig by an increasing
%   piecewise-affine bijection that sends the fraction tk_i of the range to its midpoint; the Pareto front is
%   unchanged. tk = - - - - 0.732869 0.574320 0.639090
%
% USAGE:
%   F = DTLZ1_5(x)            % Evaluate objectives at point x (nD vector)
%   [lb, ub] = DTLZ1_5('bounds')  % Get bounds
%   info = DTLZ1_5()          % Get complete problem information
%
% Reference:
%   J. F. A. Madeira,
%   MOO_Prob_Matlab: Continuous and mixed-variable MATLAB benchmark suites for multiobjective optimization,
%   2026. Zenodo, doi:10.5281/zenodo.20783713
%
nloc = 7;
mloc = 5;
lb_orig = [0;0;0;0;0;0;0];
ub_orig = [1;1;1;1;1;1;1];
lb_work = [0;0;0;0;0;0;0];
ub_work = [670.1799506077572;488.6010341748819;980866.7206657807;174.9133131553306;515.5377225034556;330051.7137833039;827.2285708281737];
scale_factors = [670.1799506077572;488.6010341748819;980866.7206657807;174.9133131553306;515.5377225034556;330051.7137833039;827.2285708281737];
contrast_ratio = 5607.730497876561;
centre_knots = [NaN;NaN;NaN;NaN;0.732869;0.574320;0.639090];   % see centre_shift

if nargin == 0
    info.name = mfilename;
    info.problem = 'DTLZ1_5';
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
    info.pf_type = 'simplex';
    info.pf_expression = 'sum(f_i) = 0.5, f_i >= 0 (simplex in R^5)';
    info.pareto_set_known = true;
    info.ps_expression = 'x_i = 0.5 for i = m..n';
    info.ideal_point = [0;0;0;0;0];
    info.nadir_point = [0.5;0.5;0.5;0.5;0.5];
    info.quality_indicators = {'HV','IGD','Purity','Spread'};
    info.reference_point_default = [0.6;0.6;0.6;0.6;0.6];
    info.pareto_note = 'DTLZ1_5 (m=5): Linear simplex PF. Ref: Deb et al. (2002).';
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
    error('Input x must have 7 components.');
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
F = DTLZ1_5_orig(x_orig);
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
% Embedded original problem function (verbatim; only renamed to DTLZ1_5_orig)
% -------------------------------------------------------------------------
function f = DTLZ1_5_orig(x)
%###############################################################################
%
%   As described by K. Deb, L. Thiele, M. Laumanns and E. Zitzler in "Scalable
%   Multi-Objective Optimization Test Problems", Congress on Evolutionary 
%   Computation (CEC'2002): 825-830, 2002.
%
%   Example DTLZ1 with M = 5 objectives.
%
%   This file is part of a collection of problems developed for
%   derivative-free multiobjective optimization in
%   J. F. A. Madeira
%   Discrete Direct Multisearch for Multiobjective Optimization, 2021.
%
%   Written by the author in February 24, 2021.
%
%    MATLAB version by J. F. A. Madeira
%   November 16, 2025
%   DTLZ1 and DTLZ3 share the same multimodal g(x); they differ only in the objective functions (DTLZ1 linear simplex, DTLZ3 spherical).
%
%   This file is part of a collection of problems developed for
%   derivative-free multiobjective optimization.
%
%###############################################################################
%
% Problem characteristics:
% - Number of variables: n >= 5 (n = 7 in this collection, i.e., k = 3)
% - Number of objectives: M = 5 (fixed)
%   Bounds: x1 in [0,1], x2 in [0,1], x3 in [0,1], x4 in [0,1], x5 in [0,1], x6 in [0,1], x7 in [0,1]
%
% - Pareto front: Linear simplex with sum(fi) = 0.5, fi in [0, 0.5]
%

% Get dimension
n = length(x);

% Fixed parameters
M = 5;  % Number of objectives (fixed for DTLZ1_5)
k = n - M + 1;  % Calculate k from dimension

% Check minimum dimension
if n < M
    error('DTLZ1_5 requires n >= M, but n = %d and M = %d', n, M);
end

% Ensure x is a column vector
x = x(:);

% Initialize objectives
f = zeros(M, 1);

% Calculate g(x) - MULTIMODAL (canonical DTLZ1, matches AMPL .mod)
% NOTE: DTLZ1 and DTLZ3 share the SAME multimodal g(x) (with cosine term).
% They differ only in the objective functions: DTLZ1 uses linear products of
% x(j) with factor 0.5 (linear simplex front); DTLZ3 uses cos(0.5*pi*x(j))
% (spherical front).
sum_term = 0;
for i = M:n
    sum_term = sum_term + ((x(i)-0.5)^2 - cos(20*pi*(x(i)-0.5)));
end
gx = 100 * (k + sum_term);

% Alternative vectorized implementation:
% gx = 100 * (k + sum((x(M:n) - 0.5).^2 - cos(20*pi*(x(M:n) - 0.5))));

% Calculate objectives
% f1
prod_term = 1;
for j = 1:(M-1)
    prod_term = prod_term * x(j);
end
f(1) = 0.5 * (1 + gx) * prod_term;

% f2 to fM
for i = 2:M
    prod_term = 1;
    for j = 1:(M-i)
        prod_term = prod_term * x(j);
    end
    f(i) = 0.5 * (1 + gx) * prod_term * (1 - x(M-i+1));
end

end

