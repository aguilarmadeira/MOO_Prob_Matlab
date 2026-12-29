function varargout = FES2(varargin)
%FES2  FES2 (n=10, m=3) test problem (heterogeneous WORK-space wrapper).
%
% INPUT SPACE (SOBOL_DIGIT_OSCILLATORY HETEROGENEITY):
%
%   x1   ∈ [0           , 889.569     ]   (range: 889.569     )
%   x2   ∈ [0           , 113.433     ]   (range: 113.433     )
%   x3   ∈ [0           , 732.987     ]   (range: 732.987     )
%   x4   ∈ [0           , 270.015     ]   (range: 270.015     )
%   x5   ∈ [0           , 812553      ]   (range: 812553      )
%   x6   ∈ [0           , 190439      ]   (range: 190439      )
%   x7   ∈ [0           , 593.535     ]   (range: 593.535     )
%   x8   ∈ [0           , 409.457     ]   (range: 409.457     )
%   x9   ∈ [0           , 948678      ]   (range: 948678      )
%   x10  ∈ [0           , 54252.8     ]   (range: 54252.8     )
%
% Effective contrast ratio (max scale factor / min scale factor): 8363.360961727398
%
% Pareto information:
%   - This is a multiobjective problem. Optimality is defined by Pareto dominance.
%   - The Pareto front of this problem is not given here.
%
% USAGE:
%   F = FES2(x)            % Evaluate objectives at point x (nD vector)
%   [lb, ub] = FES2('bounds')  % Get bounds
%   info = FES2()          % Get complete problem information
%
% Reference:
%   J. F. A. Madeira,
%   MOO_Prob_Matlab: Continuous and mixed-variable MATLAB benchmark suites for multiobjective optimization,
%   2026. Zenodo, doi:10.5281/zenodo.20783713
%
nloc = 10;
mloc = 3;
lb_orig = [0;0;0;0;0;0;0;0;0;0];
ub_orig = [1;1;1;1;1;1;1;1;1;1];
lb_work = [0;0;0;0;0;0;0;0;0;0];
ub_work = [889.5690352134322;113.4326564413251;732.9868413127248;270.0147396254734;812553.2066967617;190438.8982065346;593.5350611995818;409.4571711673158;948678.2506664145;54252.82150119598];
scale_factors = [889.5690352134322;113.4326564413251;732.9868413127248;270.0147396254734;812553.2066967617;190438.8982065346;593.5350611995818;409.4571711673158;948678.2506664145;54252.82150119598];
contrast_ratio = 8363.360961727398;

if nargin == 0
    info.name = mfilename;
    info.problem = 'FES2';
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
    info.pareto_front_known = false;
    info.pf_type = 'unknown';
    info.pf_expression = '';
    info.pareto_set_known = false;
    info.ps_expression = '';
    info.ideal_point = [];
    info.nadir_point = [];
    info.quality_indicators = {'HV','IGD','Purity','Spread'};
    info.reference_point_default = [];  % No default reference point given.
    info.pareto_note = 'FES2: Tri-objective; PF not given here. Ref: Huband et al. (2006).';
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
F = FES2_orig(x_orig);
varargout{1} = F(:);
return
end  % main wrapper function

% -------------------------------------------------------------------------
% Embedded original problem function (verbatim; only renamed to FES2_orig)
% -------------------------------------------------------------------------
function f = FES2_orig(x)
%###############################################################################
%
%   As described by Huband et al. in "A review of multiobjective test problems
%   and a scalable test problem toolkit", IEEE Transactions on Evolutionary 
%   Computation 10(5): 477-506, 2006.
%
%   Example FES2, see the previous cited paper for the original reference.
%
%   In the above paper the number of variables was left undefined. 
%   We selected n=10 as default.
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
% - Number of variables: 10 (default)
% - Number of objectives: 3
%   Bounds: x1 in [0,1], x2 in [0,1], x3 in [0,1], x4 in [0,1], x5 in [0,1], x6 in [0,1], x7 in [0,1], x8 in [0,1], x9 in [0,1], x10 in [0,1]
%
%

M = 3; % Number of objectives (fixed)

% Check dimension
n = length(x);
if n ~= 10
    error('FES2 requires exactly 10 variables, %d provided', n);
end

% Ensure x is a column vector
x = x(:);

% Initialize objectives
f = zeros(M, 1);

% Objective functions
sum1 = 0;
sum2 = 0;
sum3 = 0;
for i = 1:n
    sum1 = sum1 + (x(i) - 0.5*cos(10*pi*i/n) - 0.5)^2;
    sum2 = sum2 + abs(x(i) - sin(i-1)^2 * cos(i-1)^2)^0.5;
    sum3 = sum3 + abs(x(i) - 0.25*cos(i-1)*cos(2*(i-1)) - 0.5)^0.5;
end

f(1) = sum1;
f(2) = sum2;
f(3) = sum3;

end

