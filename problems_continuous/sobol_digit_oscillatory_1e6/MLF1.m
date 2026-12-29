function varargout = MLF1(varargin)
%MLF1  MLF1 (n=1, m=2) test problem (heterogeneous WORK-space wrapper).
%
% INPUT SPACE (SOBOL_DIGIT_OSCILLATORY HETEROGENEITY):
%
%   x1   ∈ [0           , 602.29      ]   (range: 602.29      )
%
% Effective contrast ratio (max scale factor / min scale factor): 1
%
% Pareto information:
%   Pareto front: KNOWN (convex)
%   PF expression: f1 = (1+x/20)*sin(x), f2 = (1+x/20)*cos(x), with x in the Pareto set
%   Ideal point: [-1.86461 -1.7861]
%   Nadir point: [-0.0499804 0.049982]
%   Pareto set: x in [15.7359390014477,17.3055588337863]
%   (Pareto set given in the original coordinates: x = info.to_working(x_orig) gives the point of this file)
%
% USAGE:
%   F = MLF1(x)            % Evaluate objectives at point x (nD vector)
%   [lb, ub] = MLF1('bounds')  % Get bounds
%   info = MLF1()          % Get complete problem information
%
% Reference:
%   J. F. A. Madeira,
%   MOO_Prob_Matlab: Continuous and mixed-variable MATLAB benchmark suites for multiobjective optimization,
%   2026. Zenodo, doi:10.5281/zenodo.20783713
%
nloc = 1;
mloc = 2;
lb_orig = 0;
ub_orig = 20;
lb_work = 0;
ub_work = 602.2904308335477;
scale_factors = 30.11452154167739;
contrast_ratio = 1;

if nargin == 0
    info.name = mfilename;
    info.problem = 'MLF1';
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
    info.pf_expression = 'f1 = (1+x/20)*sin(x), f2 = (1+x/20)*cos(x), with x in the Pareto set';
    info.pareto_set_known = true;
    info.ps_expression = 'x in [15.7359390014477,17.3055588337863]';
    info.ideal_point = [-1.86460816120196;-1.786097784804];
    info.nadir_point = [-0.0499804352344468;0.0499820460942473];
    info.quality_indicators = {'HV','IGD','Purity','Spread'};
    info.reference_point_default = [0.1314823373623046;0.2335900291840722];
    info.pareto_note = 'MLF1: 1D problem; the ends are the roots of tan(x) = 1/(20+x) near 5*pi and of tan(x) = -(20+x) near 5.5*pi, computed numerically. Ref: Huband et al. (2006).';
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
F = MLF1_orig(x_orig);
varargout{1} = F(:);
return
end  % main wrapper function

% -------------------------------------------------------------------------
% Embedded original problem function (verbatim; only renamed to MLF1_orig)
% -------------------------------------------------------------------------
function f = MLF1_orig(x)
% MLF1 function
%
%   As described by Huband et al. in "A review of multiobjective test problems
%   and a scalable test problem toolkit", IEEE Transactions on Evolutionary 
%   Computation 10(5): 477-506, 2006.
%
%   Example MLF1, see the previous cited paper for the original reference.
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
%   Bounds: x1 in [0,20]
%
%
%   Input: x is a scalar variable
%   Output: f is a 2-dimensional vector with the function values

% Objective function 1
f1 = (1+x/20)*sin(x);

% Objective function 2
f2 = (1+x/20)*cos(x);

% Vector of objective functions
f = [f1; f2];

% This problem has no inequality constraints

end

