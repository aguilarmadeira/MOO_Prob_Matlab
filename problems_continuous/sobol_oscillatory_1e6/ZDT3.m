function varargout = ZDT3(varargin)
%ZDT3  ZDT3 (n=30, m=2) test problem (heterogeneous WORK-space wrapper).
%
% INPUT SPACE (SOBOL_OSCILLATORY HETEROGENEITY):
%
%   x1   ∈ [0           , 149289      ]   (range: 149289      )
%   x2   ∈ [0           , 648.789     ]   (range: 648.789     )
%   x3   ∈ [0           , 399039      ]   (range: 399039      )
%   x4   ∈ [0           , 898.539     ]   (range: 898.539     )
%   x5   ∈ [0           , 86851.6     ]   (range: 86851.6     )
%   x6   ∈ [0           , 586.352     ]   (range: 586.352     )
%   x7   ∈ [0           , 336602      ]   (range: 336602      )
%   x8   ∈ [0           , 836.102     ]   (range: 836.102     )
%   x9   ∈ [0           , 211727      ]   (range: 211727      )
%   x10  ∈ [0           , 711.227     ]   (range: 711.227     )
%   x11  ∈ [0           , 461477      ]   (range: 461477      )
%   x12  ∈ [0           , 960.977     ]   (range: 960.977     )
%   x13  ∈ [0           , 55632.8     ]   (range: 55632.8     )
%   x14  ∈ [0           , 555.133     ]   (range: 555.133     )
%   x15  ∈ [0           , 305383      ]   (range: 305383      )
%   x16  ∈ [0           , 804.883     ]   (range: 804.883     )
%   x17  ∈ [0           , 180508      ]   (range: 180508      )
%   x18  ∈ [0           , 680.008     ]   (range: 680.008     )
%   x19  ∈ [0           , 430258      ]   (range: 430258      )
%   x20  ∈ [0           , 929.758     ]   (range: 929.758     )
%   x21  ∈ [0           , 118070      ]   (range: 118070      )
%   x22  ∈ [0           , 617.57      ]   (range: 617.57      )
%   x23  ∈ [0           , 367820      ]   (range: 367820      )
%   x24  ∈ [0           , 867.32      ]   (range: 867.32      )
%   x25  ∈ [0           , 242945      ]   (range: 242945      )
%   x26  ∈ [0           , 742.445     ]   (range: 742.445     )
%   x27  ∈ [0           , 492695      ]   (range: 492695      )
%   x28  ∈ [0           , 992.195     ]   (range: 992.195     )
%   x29  ∈ [0           , 4902.34     ]   (range: 4902.34     )
%   x30  ∈ [0           , 504.402     ]   (range: 504.402     )
%
% Effective contrast ratio (max scale factor / min scale factor): 976.7902917282985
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
ub_work = [149289.0625;648.7890625;399039.0625;898.5390625;86851.5625;586.3515625;336601.5625;836.1015625;211726.5625;711.2265625;461476.5625;960.9765625;55632.8125;555.1328125;305382.8125;804.8828125;180507.8125;680.0078125;430257.8125;929.7578125;118070.3125;617.5703125;367820.3125;867.3203125;242945.3125;742.4453125;492695.3125;992.1953125;4902.34375;504.40234375];
scale_factors = [149289.0625;648.7890625;399039.0625;898.5390625;86851.5625;586.3515625;336601.5625;836.1015625;211726.5625;711.2265625;461476.5625;960.9765625;55632.8125;555.1328125;305382.8125;804.8828125;180507.8125;680.0078125;430257.8125;929.7578125;118070.3125;617.5703125;367820.3125;867.3203125;242945.3125;742.4453125;492695.3125;992.1953125;4902.34375;504.40234375];
contrast_ratio = 976.7902917282985;

if nargin == 0
    info.name = mfilename;
    info.problem = 'ZDT3';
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

