function varargout = MHHM1(varargin)
%MHHM1  MHHM1 (n=1, m=3) test problem (heterogeneous WORK-space wrapper).
%
% INPUT SPACE (SOBOL_DIGIT_OSCILLATORY HETEROGENEITY):
%
%   x1   ∈ [0           , 7.86293     ]   (range: 7.86293     )
%
% Effective contrast ratio (max scale factor / min scale factor): 1
%
% Pareto information:
%   Pareto front: KNOWN (degenerate)
%   PF expression: f1 = t^2, f2 = (t-0.05)^2, f3 = (0.1-t)^2, t in [0,0.1]
%   Ideal point: [0 0 0]
%   Nadir point: [0.01 0.0025 0.01]
%   Pareto set: x in [0.8,0.9] (x = 0.8 + t)
%   (Pareto set given in the original coordinates: x = info.to_working(x_orig) gives the point of this file)
%
% USAGE:
%   F = MHHM1(x)            % Evaluate objectives at point x (nD vector)
%   [lb, ub] = MHHM1('bounds')  % Get bounds
%   info = MHHM1()          % Get complete problem information
%
% Reference:
%   J. F. A. Madeira,
%   MOO_Prob_Matlab: Continuous and mixed-variable MATLAB benchmark suites for multiobjective optimization,
%   2026. Zenodo, doi:10.5281/zenodo.20783713
%
nloc = 1;
mloc = 3;
lb_orig = 0;
ub_orig = 1;
lb_work = 0;
ub_work = 7.862926871564609;
scale_factors = 7.862926871564609;
contrast_ratio = 1;

if nargin == 0
    info.name = mfilename;
    info.problem = 'MHHM1';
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
    info.pf_type = 'degenerate';
    info.pf_expression = 'f1 = t^2, f2 = (t-0.05)^2, f3 = (0.1-t)^2, t in [0,0.1]';
    info.pareto_set_known = true;
    info.ps_expression = 'x in [0.8,0.9] (x = 0.8 + t)';
    info.ideal_point = [0;0;0];
    info.nadir_point = [0.01;0.0025;0.01];
    info.quality_indicators = {'HV','IGD','Purity','Spread'};
    info.reference_point_default = [0.011;0.00275;0.011];
    info.pareto_note = 'MHHM1: 1D tri-objective; the front is a curve. Ref: Huband et al. (2006).';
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
F = MHHM1_orig(x_orig);
varargout{1} = F(:);
return
end  % main wrapper function

% -------------------------------------------------------------------------
% Embedded original problem function (verbatim; only renamed to MHHM1_orig)
% -------------------------------------------------------------------------
function f = MHHM1_orig(x)
% MHHM1 function
%
%   As described by Huband et al. in "A review of multiobjective test problems
%   and a scalable test problem toolkit", IEEE Transactions on Evolutionary 
%   Computation 10(5): 477-506, 2006.
%
%   Example MHHM1, see the previous cited paper for the original reference.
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
% - Number of objectives: 3
%   Bounds: x1 in [0,1]
%
%
%   Input: x is a scalar variable
%   Output: f is a 3-dimensional vector with the function values

% Objective function 1
f1 = (x-0.8)^2;

% Objective function 2
f2 = (x-0.85)^2;

% Objective function 3
f3 = (x-0.9)^2;

% Vector of objective functions
f = [f1; f2; f3];

% This problem has no inequality constraints
% The bound constraints are handled by the optimization algorithm

end

