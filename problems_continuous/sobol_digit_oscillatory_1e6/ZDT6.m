function varargout = ZDT6(varargin)
%ZDT6  ZDT6 (n=10, m=2) test problem (heterogeneous WORK-space wrapper).
%
% INPUT SPACE (SOBOL_DIGIT_OSCILLATORY HETEROGENEITY):
%
%   x1   ∈ [0           , 957.376     ]   (range: 957.376     )
%   x2   ∈ [0           , 339.975     ]   (range: 339.975     )
%   x3   ∈ [0           , 662.195     ]   (range: 662.195     )
%   x4   ∈ [0           , 42.491      ]   (range: 42.491      )
%   x5   ∈ [0           , 790.522     ]   (range: 790.522     )
%   x6   ∈ [0           , 413176      ]   (range: 413176      )
%   x7   ∈ [0           , 587042      ]   (range: 587042      )
%   x8   ∈ [0           , 211296      ]   (range: 211296      )
%   x9   ∈ [0           , 924835      ]   (range: 924835      )
%   x10  ∈ [0           , 311.048     ]   (range: 311.048     )
%
% Effective contrast ratio (max scale factor / min scale factor): 21765.41349401332
%
% Pareto information:
%   Pareto front: KNOWN (concave)
%   PF expression: f2 = 1 - f1^2, f1 in [f1_min, 1]
%   Ideal point: [0.280775 0]
%   Nadir point: [1 0.921165]
%   Pareto set: x1 in [0,1], x_i = 0 for i = 2..n
%   (Pareto set given in the original coordinates: x = info.to_working(x_orig) gives the point of this file)
%
% USAGE:
%   F = ZDT6(x)            % Evaluate objectives at point x (nD vector)
%   [lb, ub] = ZDT6('bounds')  % Get bounds
%   info = ZDT6()          % Get complete problem information
%
% Reference:
%   J. F. A. Madeira,
%   MOO_Prob_Matlab: Continuous and mixed-variable MATLAB benchmark suites for multiobjective optimization,
%   2026. Zenodo, doi:10.5281/zenodo.20783713
%
nloc = 10;
mloc = 2;
lb_orig = [0;0;0;0;0;0;0;0;0;0];
ub_orig = [1;1;1;1;1;1;1;1;1;1];
lb_work = [0;0;0;0;0;0;0;0;0;0];
ub_work = [957.3756419431355;339.9747383791897;662.1946843001108;42.49104942264617;790.5215979122745;413176.4028594088;587041.905709957;211296.3266970214;924835.2604784499;311.0475480941549];
scale_factors = [957.3756419431355;339.9747383791897;662.1946843001108;42.49104942264617;790.5215979122745;413176.4028594088;587041.905709957;211296.3266970214;924835.2604784499;311.0475480941549];
contrast_ratio = 21765.41349401332;

if nargin == 0
    info.name = mfilename;
    info.problem = 'ZDT6';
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
    info.pf_expression = 'f2 = 1 - f1^2, f1 in [f1_min, 1]';
    info.pareto_set_known = true;
    info.ps_expression = 'x1 in [0,1], x_i = 0 for i = 2..n';
    info.ideal_point = [0.2807753188153697;0];
    info.nadir_point = [1;0.9211652203441275];
    info.quality_indicators = {'HV','IGD','Purity','Spread'};
    info.reference_point_default = [1.1;1.1];
    info.pareto_note = 'ZDT6: Concave PF, non-uniform density. The smallest f1, f1_min, was computed numerically; it is also in info.f1_min_approx. Ref: Zitzler et al. (2000).';
    info.f1_min_approx = 0.2807753188153697;  % computed numerically, rounded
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
    error('Input x must have 10 components.');
end
if any(isnan(x))
    error('Input x contains NaN.');
end
range = ub_work - lb_work;
range(range == 0) = 1;
t = (x - lb_work)./range;
t = max(0, min(1, t));
x_orig = lb_orig + t.*(ub_orig - lb_orig);
F = ZDT6_orig(x_orig);
varargout{1} = F(:);
return
end  % main wrapper function

% -------------------------------------------------------------------------
% Embedded original problem function (verbatim; only renamed to ZDT6_orig)
% -------------------------------------------------------------------------
function f = ZDT6_orig(x)
% ZDT6 function
%
%   As described by E. Zitzler, K. Deb, and L. Thiele in "Comparison of
%   Multiobjective Evolutionary Algorithms: Empirical Results", Evolutionary 
%   Computation 8(2): 173-195, 2000
%
%   Example T6.
%
%   This file is part of a collection of problems developed for
%   derivative-free multiobjective optimization in
%   A. L. Custódio, J. F. A. Madeira, A. I. F. Vaz, and L. N. Vicente,
%   Direct Multisearch for Multiobjective Optimization, 2011.
%
%   Written by the authors in June 1, 2010.
%   Adapted to MATLAB format in November 2025.
%
%   Input: x is a m-dimensional vector, where m = 10
%
%   Problem characteristics:
%   m = 10 variables; 2 objectives.
%   Bounds: x1 in [0,1], x2 in [0,1], x3 in [0,1], x4 in [0,1], x5 in [0,1], x6 in [0,1], x7 in [0,1], x8 in [0,1], x9 in [0,1], x10 in [0,1]
%
%   Output: f is a 2-dimensional vector with the function values
%          handled by the optimization algorithm)

% Parameters
m = 10;
pi = 4*atan(1);

% Objective function 1 - Non-uniform function
f1 = 1 - exp(-4*x(1)) * (sin(6*pi*x(1)))^6;

% Calculate g(x) - Uses a power of 1/4
gx = 1 + 9 * ((sum(x(2:m)))/(m-1))^0.25;

% Calculate h - Similar to ZDT2: uses (f1/gx)^2
h = 1 - (f1/gx)^2;

% Objective function 2
f2 = gx * h;

% Vector of objective functions
f = [f1; f2];


end

