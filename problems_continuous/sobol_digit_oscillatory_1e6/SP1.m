function varargout = SP1(varargin)
%SP1  SP1 (n=2, m=2) test problem (heterogeneous WORK-space wrapper).
%
% INPUT SPACE (SOBOL_DIGIT_OSCILLATORY HETEROGENEITY):
%
%   x1   ∈ [-819260     , 4.0963e+06  ]   (range: 4.91556e+06 )
%   x2   ∈ [-421.087    , 2105.44     ]   (range: 2526.52     )
%
% Effective contrast ratio (max scale factor / min scale factor): 1945.58152818091
%
% Pareto information:
%   Pareto front: KNOWN (convex)
%   PF expression: f1 = 4*(1-w)^2*(1+w^2)/D^2, f2 = 4*w^2*(1+(1-w)^2)/D^2, with D = 1+w-w^2 and w in [0,1]
%   Ideal point: [0 0]
%   Nadir point: [4 4]
%   Pareto set: x1 = 1 + 2*(1-w)/D, x2 = 3 - 2*w/D, with D = 1+w-w^2 and w in [0,1]
%   (Pareto set given in the original coordinates: x = info.to_working(x_orig) gives the point of this file)
%
% USAGE:
%   F = SP1(x)            % Evaluate objectives at point x (nD vector)
%   [lb, ub] = SP1('bounds')  % Get bounds
%   info = SP1()          % Get complete problem information
%
% Reference:
%   J. F. A. Madeira,
%   MOO_Prob_Matlab: Continuous and mixed-variable MATLAB benchmark suites for multiobjective optimization,
%   2026. Zenodo, doi:10.5281/zenodo.20783713
%
nloc = 2;
mloc = 2;
lb_orig = [-1;-1];
ub_orig = [5;5];
lb_work = [-819259.6858632909;-421.0873068009062];
ub_work = [4096298.429316455;2105.436534004531];
scale_factors = [819259.6858632909;421.0873068009063];
contrast_ratio = 1945.58152818091;

if nargin == 0
    info.name = mfilename;
    info.problem = 'SP1';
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
    info.pf_expression = 'f1 = 4*(1-w)^2*(1+w^2)/D^2, f2 = 4*w^2*(1+(1-w)^2)/D^2, with D = 1+w-w^2 and w in [0,1]';
    info.pareto_set_known = true;
    info.ps_expression = 'x1 = 1 + 2*(1-w)/D, x2 = 3 - 2*w/D, with D = 1+w-w^2 and w in [0,1]';
    info.ideal_point = [0;0];
    info.nadir_point = [4;4];
    info.quality_indicators = {'HV','IGD','Purity','Spread'};
    info.reference_point_default = [4.4;4.4];
    info.pareto_note = 'SP1: Two strictly convex quadratics; w is the weight of f1. Ref: Huband et al. (2006).';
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
    error('Input x must have 2 components.');
end
if any(isnan(x))
    error('Input x contains NaN.');
end
range = ub_work - lb_work;
range(range == 0) = 1;
t = (x - lb_work)./range;
t = max(0, min(1, t));
x_orig = lb_orig + t.*(ub_orig - lb_orig);
F = SP1_orig(x_orig);
varargout{1} = F(:);
return
end  % main wrapper function

% -------------------------------------------------------------------------
% Embedded original problem function (verbatim; only renamed to SP1_orig)
% -------------------------------------------------------------------------
function f = SP1_orig(x)
% SP1 function
%
%   As described by Huband et al. in "A review of multiobjective test problems
%   and a scalable test problem toolkit", IEEE Transactions on Evolutionary 
%   Computation 10(5): 477-506, 2006.
%
%   Example SP1, see the previous cited paper for the original reference.
%
%   In the above paper the variables bounds were not set.
%   We considered -1<=x[i]<=5, i=1,2.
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
% - Number of variables: 2
% - Number of objectives: 2
%   Bounds: x1 in [-1,5], x2 in [-1,5]
%
%
%   Input: x is a 2-dimensional vector
%   Output: f is a 2-dimensional vector with the function values

% Objective function 1
f1 = (x(1)-1)^2 + (x(1)-x(2))^2;

% Objective function 2
f2 = (x(2)-3)^2 + (x(1)-x(2))^2;

% Vector of objective functions
f = [f1; f2];

% This problem has no inequality constraints

end

