function varargout = Sch1(varargin)
%SCH1  Sch1 (n=1, m=2) test problem (heterogeneous WORK-space wrapper).
%
% INPUT SPACE (SOBOL_DIGIT_OSCILLATORY HETEROGENEITY):
%
%   x1   ∈ [0           , 1699.43     ]   (range: 1699.43     )
%
% Effective contrast ratio (max scale factor / min scale factor): 1
%
% Pareto information:
%   Pareto front: KNOWN (disconnected)
%   PF expression: f2 = (3 - f1)^2 for f1 in [-1,0); f2 = (1 - f1)^2 for f1 in [0,1] (2 segments)
%   Ideal point: [-1 0]
%   Nadir point: [1 16]
%   Pareto set: x in [1,2) U [4,5]
%   (Pareto set given in the original coordinates: x = info.to_working(x_orig) gives the point of this file)
%
% USAGE:
%   F = Sch1(x)            % Evaluate objectives at point x (nD vector)
%   [lb, ub] = Sch1('bounds')  % Get bounds
%   info = Sch1()          % Get complete problem information
%
% Reference:
%   J. F. A. Madeira,
%   MOO_Prob_Matlab: Continuous and mixed-variable MATLAB benchmark suites for multiobjective optimization,
%   2026. Zenodo, doi:10.5281/zenodo.20783713
%
nloc = 1;
mloc = 2;
lb_orig = 0;
ub_orig = 5;
lb_work = 0;
ub_work = 1699.4265960839;
scale_factors = 339.8853192167799;
contrast_ratio = 1;

if nargin == 0
    info.name = mfilename;
    info.problem = 'Sch1';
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
    info.pf_type = 'disconnected';
    info.pf_expression = 'f2 = (3 - f1)^2 for f1 in [-1,0); f2 = (1 - f1)^2 for f1 in [0,1] (2 segments)';
    info.pareto_set_known = true;
    info.ps_expression = 'x in [1,2) U [4,5]';
    info.ideal_point = [-1;0];
    info.nadir_point = [1;16];
    info.quality_indicators = {'HV','IGD','Purity','Spread'};
    info.reference_point_default = [1.1;17.6];
    info.pareto_note = 'Sch1: Piecewise-linear f1 and f2 = (x-5)^2; disconnected PF (2 segments). This is not Schaffer N.1 (see MOP1). Ref: Huband et al. (2006).';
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
    error('Input x must have 1 components.');
end
if any(isnan(x))
    error('Input x contains NaN.');
end
range = ub_work - lb_work;
range(range == 0) = 1;
t = (x - lb_work)./range;
t = max(0, min(1, t));
x_orig = lb_orig + t.*(ub_orig - lb_orig);
F = Sch1_orig(x_orig);
varargout{1} = F(:);
return
end  % main wrapper function

% -------------------------------------------------------------------------
% Embedded original problem function (verbatim; only renamed to Sch1_orig)
% -------------------------------------------------------------------------
function f = Sch1_orig(x)
% SCH1 function
%
%   As described by Huband et al. in "A review of multiobjective test problems
%   and a scalable test problem toolkit", IEEE Transactions on Evolutionary 
%   Computation 10(5): 477-506, 2006.
%
%   Example Sch1, see the previous cited paper for the original reference.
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
% - Number of variables: 1
% - Number of objectives: 2
%   Bounds: x1 in [0,5]
%
%
%   Input: x is a scalar variable
%   Output: f is a 2-dimensional vector with the function values

% Objective function 1
if x <= 1
    f1 = -x;
elseif x <= 3
    f1 = -2 + x;
elseif x <= 4
    f1 = 4 - x;
else
    f1 = -4 + x;
end

% Objective function 2
f2 = (x-5)^2;

% Vector of objective functions
f = [f1; f2];

% This problem has no inequality constraints

end

