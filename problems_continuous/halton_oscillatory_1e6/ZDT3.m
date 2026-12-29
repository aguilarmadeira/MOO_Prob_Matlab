function varargout = ZDT3(varargin)
%ZDT3  ZDT3 (n=30, m=2) test problem (heterogeneous WORK-space wrapper).
%
% INPUT SPACE (HALTON_OSCILLATORY HETEROGENEITY):
%
%   x1   ∈ [0           , 500500      ]   (range: 500500      )
%   x2   ∈ [0           , 250.75      ]   (range: 250.75      )
%   x3   ∈ [0           , 750250      ]   (range: 750250      )
%   x4   ∈ [0           , 125.875     ]   (range: 125.875     )
%   x5   ∈ [0           , 625375      ]   (range: 625375      )
%   x6   ∈ [0           , 375.625     ]   (range: 375.625     )
%   x7   ∈ [0           , 875125      ]   (range: 875125      )
%   x8   ∈ [0           , 63.4375     ]   (range: 63.4375     )
%   x9   ∈ [0           , 562938      ]   (range: 562938      )
%   x10  ∈ [0           , 313.188     ]   (range: 313.188     )
%   x11  ∈ [0           , 812688      ]   (range: 812688      )
%   x12  ∈ [0           , 188.312     ]   (range: 188.312     )
%   x13  ∈ [0           , 687812      ]   (range: 687812      )
%   x14  ∈ [0           , 438.062     ]   (range: 438.062     )
%   x15  ∈ [0           , 937562      ]   (range: 937562      )
%   x16  ∈ [0           , 32.2188     ]   (range: 32.2188     )
%   x17  ∈ [0           , 531719      ]   (range: 531719      )
%   x18  ∈ [0           , 281.969     ]   (range: 281.969     )
%   x19  ∈ [0           , 781469      ]   (range: 781469      )
%   x20  ∈ [0           , 157.094     ]   (range: 157.094     )
%   x21  ∈ [0           , 656594      ]   (range: 656594      )
%   x22  ∈ [0           , 406.844     ]   (range: 406.844     )
%   x23  ∈ [0           , 906344      ]   (range: 906344      )
%   x24  ∈ [0           , 94.6562     ]   (range: 94.6562     )
%   x25  ∈ [0           , 594156      ]   (range: 594156      )
%   x26  ∈ [0           , 344.406     ]   (range: 344.406     )
%   x27  ∈ [0           , 843906      ]   (range: 843906      )
%   x28  ∈ [0           , 219.531     ]   (range: 219.531     )
%   x29  ∈ [0           , 719031      ]   (range: 719031      )
%   x30  ∈ [0           , 469.281     ]   (range: 469.281     )
%
% Effective contrast ratio (max scale factor / min scale factor): 29099.90300678953
%
% Pareto information:
%   Pareto front: KNOWN (disconnected)
%   PF expression: f2 = 1 - sqrt(f1) - f1*sin(10*pi*f1), f1 in [0,0.0830015349269116] U (0.1822287280294,0.25776236338783] U (0.409313674808657,0.45388210408883] U (0.618396794439266,0.652511703804663] U (0.823331798326633,0.851832865436414] (5 segments)
%   Ideal point: [0 -0.773369]
%   Nadir point: [0.851833 1]
%   Pareto set: x1 in [0,0.0830015349269116] U (0.1822287280294,0.25776236338783] U (0.409313674808657,0.45388210408883] U (0.618396794439266,0.652511703804663] U (0.823331798326633,0.851832865436414], x_i = 0 for i = 2..n
%   (Pareto set given in the original coordinates: x = info.to_working(x_orig) gives the point of this file)
%
% USAGE:
%   F = ZDT3(x)            % Evaluate objectives at point x (nD vector)
%   [lb, ub] = ZDT3('bounds')  % Get bounds
%   info = ZDT3()          % Get complete problem information
%
% Reference:
%   J. F. A. Madeira,
%   MOO_Prob_Matlab: Continuous and mixed-variable MATLAB benchmark suites for multiobjective optimization,
%   2026. Zenodo, doi:10.5281/zenodo.20783713
%
nloc = 30;
mloc = 2;
lb_orig = [0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0];
ub_orig = [1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1];
lb_work = [0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0];
ub_work = [500500;250.75;750250;125.875;625375;375.625;875125;63.4375;562937.5;313.1875;812687.5;188.3125;687812.5;438.0625;937562.5;32.21875;531718.75;281.96875;781468.75;157.09375;656593.75;406.84375;906343.75;94.65625;594156.25;344.40625;843906.25;219.53125;719031.25;469.28125];
scale_factors = [500500;250.75;750250;125.875;625375;375.625;875125;63.4375;562937.5;313.1875;812687.5;188.3125;687812.5;438.0625;937562.5;32.21875;531718.75;281.96875;781468.75;157.09375;656593.75;406.84375;906343.75;94.65625;594156.25;344.40625;843906.25;219.53125;719031.25;469.28125];
contrast_ratio = 29099.90300678953;

if nargin == 0
    info.name = mfilename;
    info.problem = 'ZDT3';
    info.source = 'MOModels_Matlab';
    info.dimension = nloc;
    info.n = nloc; info.m = mloc;
    info.type = 'MOO';
    info.strategy = 'halton_oscillatory';
    info.kappa = 1000000;
    info.lb_orig = lb_orig; info.ub_orig = ub_orig;
    info.lb_work = lb_work; info.ub_work = ub_work;
    info.scale_factors = scale_factors;
    info.contrast_ratio = contrast_ratio;
    info.pareto_front_known = true;
    info.pf_type = 'disconnected';
    info.pf_expression = 'f2 = 1 - sqrt(f1) - f1*sin(10*pi*f1), f1 in [0,0.0830015349269116] U (0.1822287280294,0.25776236338783] U (0.409313674808657,0.45388210408883] U (0.618396794439266,0.652511703804663] U (0.823331798326633,0.851832865436414] (5 segments)';
    info.pareto_set_known = true;
    info.ps_expression = 'x1 in [0,0.0830015349269116] U (0.1822287280294,0.25776236338783] U (0.409313674808657,0.45388210408883] U (0.618396794439266,0.652511703804663] U (0.823331798326633,0.851832865436414], x_i = 0 for i = 2..n';
    info.ideal_point = [0;-0.7733690123266405];
    info.nadir_point = [0.8518328654364139;1];
    info.quality_indicators = {'HV','IGD','Purity','Spread'};
    info.reference_point_default = [0.9370161519800549;1.177336901232664];
    info.pareto_note = 'ZDT3: Disconnected PF (5 segments); segment limits, ideal and nadir points computed numerically. Ref: Zitzler et al. (2000).';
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
    error('Input x must have 30 components.');
end
if any(isnan(x))
    error('Input x contains NaN.');
end
range = ub_work - lb_work;
range(range == 0) = 1;
t = (x - lb_work)./range;
t = max(0, min(1, t));
x_orig = lb_orig + t.*(ub_orig - lb_orig);
F = ZDT3_orig(x_orig);
varargout{1} = F(:);
return
end  % main wrapper function

% -------------------------------------------------------------------------
% Embedded original problem function (verbatim; only renamed to ZDT3_orig)
% -------------------------------------------------------------------------
function f = ZDT3_orig(x)
% ZDT3 function
%
%   As described by E. Zitzler, K. Deb, and L. Thiele in "Comparison of
%   Multiobjective Evolutionary Algorithms: Empirical Results", Evolutionary 
%   Computation 8(2): 173-195, 2000
%
%   Example T3.
%
%   This file is part of a collection of problems developed for
%   derivative-free multiobjective optimization in
%   A. L. Custódio, J. F. A. Madeira, A. I. F. Vaz, and L. N. Vicente,
%   Direct Multisearch for Multiobjective Optimization, 2011.
%
%   Written by the authors in June 1, 2010.
%   Adapted to MATLAB format in November 2025.
%
%   Input: x is a m-dimensional vector, where m = 30
%
%   Problem characteristics:
%   m = 30 variables; 2 objectives.
%   Bounds: x1 in [0,1], x2 in [0,1], x3 in [0,1], x4 in [0,1], x5 in [0,1], x6 in [0,1], x7 in [0,1], x8 in [0,1], x9 in [0,1], x10 in [0,1], x11 in [0,1], x12 in [0,1], x13 in [0,1], x14 in [0,1], x15 in [0,1], x16 in [0,1], x17 in [0,1], x18 in [0,1], x19 in [0,1], x20 in [0,1], x21 in [0,1], x22 in [0,1], x23 in [0,1], x24 in [0,1], x25 in [0,1], x26 in [0,1], x27 in [0,1], x28 in [0,1], x29 in [0,1], x30 in [0,1]
%
%   Output: f is a 2-dimensional vector with the function values
%          handled by the optimization algorithm)

% Parameters
m = 30;
pi = 4*atan(1);

% Objective function 1
f1 = x(1);

% Calculate g(x)
gx = 1 + 9/(m-1) * sum(x(2:m));

% Calculate h - Note that it differs from ZDT1 and ZDT2: it has a sine term
h = 1 - sqrt(f1/gx) - (f1/gx)*sin(10*pi*f1);

% Objective function 2
f2 = gx * h;

% Vector of objective functions
f = [f1; f2];


end

