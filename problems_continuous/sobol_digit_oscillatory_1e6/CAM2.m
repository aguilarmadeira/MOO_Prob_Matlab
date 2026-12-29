function varargout = CAM2(varargin)
%CAM2  CAM2 (n=2, m=2) test problem (heterogeneous WORK-space wrapper).
%
% INPUT SPACE (SOBOL_DIGIT_OSCILLATORY HETEROGENEITY):
%
%   x1   ∈ [32516.9     , 325169      ]   (range: 292652      )
%   x2   ∈ [0           , 890361      ]   (range: 890361      )
%
% Effective contrast ratio (max scale factor / min scale factor): 2.738147941733374
%
% Pareto information:
%   Pareto front: KNOWN (convex)
%   PF expression: f2 = 0.3441713053163959/f1, f1 in [0.1,1]
%   Ideal point: [0.1 0.344171]
%   Nadir point: [1 3.44171]
%   Pareto set: x1 in [0.1,1], x2 = 0.8999971510767141
%   (Pareto set given in the original coordinates: x = info.to_working(x_orig) gives the point of this file)
%
% USAGE:
%   F = CAM2(x)            % Evaluate objectives at point x (nD vector)
%   [lb, ub] = CAM2('bounds')  % Get bounds
%   info = CAM2()          % Get complete problem information
%
% Reference:
%   J. F. A. Madeira,
%   MOO_Prob_Matlab: Continuous and mixed-variable MATLAB benchmark suites for multiobjective optimization,
%   2026. Zenodo, doi:10.5281/zenodo.20783713
%
nloc = 2;
mloc = 2;
lb_orig = [0.1;0];
ub_orig = [1;1];
lb_work = [32516.90371568222;0];
ub_work = [325169.037156822;890360.9298063752];
scale_factors = [325169.037156822;890360.9298063752];
contrast_ratio = 2.738147941733374;

if nargin == 0
    info.name = mfilename;
    info.problem = 'CAM2';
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
    info.pf_expression = 'f2 = 0.3441713053163959/f1, f1 in [0.1,1]';
    info.pareto_set_known = true;
    info.ps_expression = 'x1 in [0.1,1], x2 = 0.8999971510767141';
    info.ideal_point = [0.1;0.3441713053163959];
    info.nadir_point = [1;3.441713053163959];
    info.quality_indicators = {'HV','IGD','Purity','Spread'};
    info.reference_point_default = [1.09;3.751467227948716];
    info.pareto_note = 'CAM2: f2 = g(x2)/x1, with the global minimum of the numerator; both numbers are rounded. Ref: Custodio & Madeira (2018), adapted from Deb (1999).';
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
F = CAM2_orig(x_orig);
varargout{1} = F(:);
return
end  % main wrapper function

% -------------------------------------------------------------------------
% Embedded original problem function (verbatim; only renamed to CAM2_orig)
% -------------------------------------------------------------------------
function f = CAM2_orig(x)
%###############################################################################
%
%   As described by A. L. Custódio and J. F. A. Madeira in "MultiGLODS: Global
%   and Local Multiobjective Optimization using Direct Search", Journal of
%   Global Optimization 72(2): 323-345, 2018, Section 4.1. Adapted from
%   Section 4.1 of K. Deb, "Multi-objective Genetic Algorithms: Problem
%   Difficulties and Construction of Test Problems", Evolutionary Computation 
%   7(3): 205-230, 1999.
%
%   This file is part of a collection of problems developed for
%   derivative-free multiobjective optimization in
%   J. F. A. Madeira
%   Discrete Direct Multisearch for Multiobjective Optimization, 2021.
%
%   Written by the author in February 24, 2021.
%
%   MATLAB version by J. F. A. Madeira
%   November 7, 2025
%
%###############################################################################
%
% Problem characteristics:
% - Number of variables: 2
% - Number of objectives: 2
%   Bounds: x1 in [0.1,1], x2 in [0,1]
%
%

M = 2; % Number of objectives (fixed)

% Check dimension
n = length(x);
if n ~= 2
    error('CAM2 requires exactly 2 variables, %d provided', n);
end

% Ensure x is a column vector
x = x(:);

% Initialize objectives
f = zeros(M, 1);

% g function
gx = 2 - exp(-((x(2)-0.2)/0.004)^2) - 0.8*exp(-((x(2)-0.6)/0.4)^2) - 1.2*exp(-((x(2)-0.9)/0.002)^2);

% Objective functions
f(1) = x(1);
f(2) = gx/x(1);

end

