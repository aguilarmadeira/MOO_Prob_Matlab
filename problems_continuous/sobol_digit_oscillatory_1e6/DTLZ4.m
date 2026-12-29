function varargout = DTLZ4(varargin)
%DTLZ4  DTLZ4 (n=12, m=3) test problem (heterogeneous WORK-space wrapper).
%
% INPUT SPACE (SOBOL_DIGIT_OSCILLATORY HETEROGENEITY):
%
%   x1   ∈ [0           , 519.797     ]   (range: 519.797     )
%   x2   ∈ [0           , 62.7652     ]   (range: 62.7652     )
%   x3   ∈ [0           , 761559      ]   (range: 761559      )
%   x4   ∈ [0           , 288.919     ]   (range: 288.919     )
%   x5   ∈ [0           , 690658      ]   (range: 690658      )
%   x6   ∈ [0           , 233565      ]   (range: 233565      )
%   x7   ∈ [0           , 963639      ]   (range: 963639      )
%   x8   ∈ [0           , 490937      ]   (range: 490937      )
%   x9   ∈ [0           , 577.025     ]   (range: 577.025     )
%   x10  ∈ [0           , 97555.8     ]   (range: 97555.8     )
%   x11  ∈ [0           , 834276      ]   (range: 834276      )
%   x12  ∈ [0           , 370415      ]   (range: 370415      )
%
% Effective contrast ratio (max scale factor / min scale factor): 15353.08678161245
%
% Pareto information:
%   Pareto front: KNOWN (sphere)
%   PF expression: sum(f_i^2) = 1, f_i >= 0 (same as DTLZ2, biased density)
%   Ideal point: [0 0 0]
%   Nadir point: [1 1 1]
%   Pareto set: x_i = 0.5 for i = m..n
%   (Pareto set given in the original coordinates: x = info.to_working(x_orig) gives the point of this file)
%
% Centre shift (since 1.1.0, positions of 1.2.0):
%   The centre of the box is not Pareto optimal. Working coordinates are mapped to x_orig by an increasing
%   piecewise-affine bijection that sends the fraction tk_i of the range to its midpoint; the Pareto front is
%   unchanged. tk = - - 0.383575 0.226070 0.460028 0.483413 0.631209 0.217784 0.288653 0.439000 0.768325 0.297511
%
% USAGE:
%   F = DTLZ4(x)            % Evaluate objectives at point x (nD vector)
%   [lb, ub] = DTLZ4('bounds')  % Get bounds
%   info = DTLZ4()          % Get complete problem information
%
% Reference:
%   J. F. A. Madeira,
%   MOO_Prob_Matlab: Continuous and mixed-variable MATLAB benchmark suites for multiobjective optimization,
%   2026. Zenodo, doi:10.5281/zenodo.20783713
%
nloc = 12;
mloc = 3;
lb_orig = [0;0;0;0;0;0;0;0;0;0;0;0];
ub_orig = [1;1;1;1;1;1;1;1;1;1;1;1];
lb_work = [0;0;0;0;0;0;0;0;0;0;0;0];
ub_work = [519.7965240477241;62.76517958264345;761559.2797950908;288.9187967665956;690657.7415539346;233564.8278962389;963639.2489958145;490937.1932839199;577.0254011309838;97555.81563730165;834275.8200718106;370415.3731433601];
scale_factors = [519.7965240477241;62.76517958264345;761559.2797950908;288.9187967665956;690657.7415539346;233564.8278962389;963639.2489958145;490937.1932839199;577.0254011309838;97555.81563730165;834275.8200718106;370415.3731433601];
contrast_ratio = 15353.08678161245;
centre_knots = [NaN;NaN;0.383575;0.226070;0.460028;0.483413;0.631209;0.217784;0.288653;0.439000;0.768325;0.297511];   % see centre_shift

if nargin == 0
    info.name = mfilename;
    info.problem = 'DTLZ4';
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
    info.pf_type = 'sphere';
    info.pf_expression = 'sum(f_i^2) = 1, f_i >= 0 (same as DTLZ2, biased density)';
    info.pareto_set_known = true;
    info.ps_expression = 'x_i = 0.5 for i = m..n';
    info.ideal_point = [0;0;0];
    info.nadir_point = [1;1;1];
    info.quality_indicators = {'HV','IGD','Purity','Spread'};
    info.reference_point_default = [1.1;1.1;1.1];
    info.pareto_note = 'DTLZ4 (m=3): Same PF as DTLZ2; biased search. The power alpha=100 applies to the position variables only; g is that of DTLZ2 (since 1.1.0). Ref: Deb et al. (2002).';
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
    error('Input x must have 12 components.');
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
F = DTLZ4_orig(x_orig);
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
% Embedded original problem function (verbatim; only renamed to DTLZ4_orig)
% -------------------------------------------------------------------------
function f = DTLZ4_orig(x)
%###############################################################################
%
%   As described by K. Deb, L. Thiele, M. Laumanns and E. Zitzler in "Scalable
%   Multi-Objective Optimization Test Problems", Congress on Evolutionary 
%   Computation (CEC'2002): 825-830, 2002.
%
%   Example DTLZ4.
%
%   This file is part of a collection of problems developed for
%   derivative-free multiobjective optimization in
%   A. L. Custódio, J. F. A. Madeira, A. I. F. Vaz, and L. N. Vicente,
%   Direct Multisearch for Multiobjective Optimization, 2011.
%
%   Written by the authors in June 1, 2010.
%
%   MATLAB version by J. F. A. Madeira
%   November 7, 2025
%
%###############################################################################
%
% Problem characteristics:
% - Number of variables: n >= M (default n = 12 for M = 3)
% - Number of objectives: M >= 2 (default M = 3)
%   Bounds: x1 in [0,1], x2 in [0,1], x3 in [0,1], x4 in [0,1], x5 in [0,1], x6 in [0,1], x7 in [0,1], x8 in [0,1], x9 in [0,1], x10 in [0,1], x11 in [0,1], x12 in [0,1]
%
%


% Fixed parameters for DTLZ4
M = 3;  % Number of objectives (fixed)
n = length(x);

% Check minimum dimension
if n < M
    error('DTLZ4 requires n >= M, but n = %d and M = %d', n, M);
end

% Calculate k (number of variables in g function)
k = n - M + 1;

% Ensure x is a column vector
x = x(:);

% Parameter
alpha = 100;

% Initialize objectives
f = zeros(M, 1);

% Transform variables
y = x.^alpha;

% Calculate g(x)
gx = 0;
for i = M:n
    gx = gx + (x(i) - 0.5)^2;
end

% Calculate objectives
% f1
prod_term = 1;
for j = 1:(M-1)
    prod_term = prod_term * cos(0.5*pi*y(j));
end
f(1) = (1 + gx) * prod_term;

% f2 to fM
for i = 2:M
    prod_term = 1;
    for j = 1:(M-i)
        prod_term = prod_term * cos(0.5*pi*y(j));
    end
    f(i) = (1 + gx) * prod_term * sin(0.5*pi*y(M-i+1));
end

end

