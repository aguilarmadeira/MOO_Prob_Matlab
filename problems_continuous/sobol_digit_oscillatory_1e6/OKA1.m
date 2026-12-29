function varargout = OKA1(varargin)
%OKA1  OKA1 (n=2, m=2) test problem (heterogeneous WORK-space wrapper).
%
% INPUT SPACE (SOBOL_DIGIT_OSCILLATORY HETEROGENEITY):
%
%   x1   ∈ [1.56215     , 7.66734     ]   (range: 6.10519     )
%   x2   ∈ [-1.1031e+06 , 3.93127e+06 ]   (range: 5.03437e+06 )
%
% Effective contrast ratio (max scale factor / min scale factor): 674314.2007374822
%
% Pareto information:
%   Pareto front: KNOWN (convex)
%   PF expression: f2 = sqrt(2*pi) - sqrt(f1), f1 in [0,2*pi]
%   Ideal point: [0 0]
%   Nadir point: [6.28319 2.50663]
%   Pareto set: y1 in [0,2*pi], y2 = 3*cos(y1) + 3, where x1 = cos(pi/12)*y1 + sin(pi/12)*y2 and x2 = -sin(pi/12)*y1 + cos(pi/12)*y2
%   (Pareto set given in the original coordinates: x = info.to_working(x_orig) gives the point of this file)
%
% USAGE:
%   F = OKA1(x)            % Evaluate objectives at point x (nD vector)
%   [lb, ub] = OKA1('bounds')  % Get bounds
%   info = OKA1()          % Get complete problem information
%
% Reference:
%   J. F. A. Madeira,
%   MOO_Prob_Matlab: Continuous and mixed-variable MATLAB benchmark suites for multiobjective optimization,
%   2026. Zenodo, doi:10.5281/zenodo.20783713
%
nloc = 2;
mloc = 2;
lb_orig = [1.552914270615124;-1.626208021406409];
ub_orig = [7.6220052301799;5.79555495773441];
lb_work = [1.56215141582152;-1103097.88156396];
ub_work = [7.667342935169362;3931270.976535559];
scale_factors = [1.005948264744026;678325.2001241251];
contrast_ratio = 674314.2007374822;

if nargin == 0
    info.name = mfilename;
    info.problem = 'OKA1';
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
    info.pf_expression = 'f2 = sqrt(2*pi) - sqrt(f1), f1 in [0,2*pi]';
    info.pareto_set_known = true;
    info.ps_expression = 'y1 in [0,2*pi], y2 = 3*cos(y1) + 3, where x1 = cos(pi/12)*y1 + sin(pi/12)*y2 and x2 = -sin(pi/12)*y1 + cos(pi/12)*y2';
    info.ideal_point = [0;0];
    info.nadir_point = [6.283185307179586;2.506628274631];
    info.quality_indicators = {'HV','IGD','Purity','Spread'};
    info.reference_point_default = [6.911503837897546;2.7572911020941];
    info.pareto_note = 'OKA1: The cube-root term vanishes on the Pareto set. In double precision that term leaves up to about 3e-5 there. That term is also about 1e-5 at the corner of the box where f1 = 0, because the limits are rounded; the ideal, nadir and reference points and the hypervolume are those of the exact formula. That the points with y1 > 2*pi are dominated was checked numerically. Ref: Okabe et al. (2004).';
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
F = OKA1_orig(x_orig);
varargout{1} = F(:);
return
end  % main wrapper function

% -------------------------------------------------------------------------
% Embedded original problem function (verbatim; only renamed to OKA1_orig)
% -------------------------------------------------------------------------
function f = OKA1_orig(x)
% OKA1 function
%
%   As described by T. Okabe, Y. Jin, M. Olhofer, and B. Sendhoff. "On test
%   functions for evolutionary multi-objective optimization.", Parallel
%   Problem Solving from Nature, VIII, LNCS 3242, Springer, pp.792-802,
%   September 2004.
%
%   Test function OKA1.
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
%   Bounds: x1 in [1.55291427062,7.62200523018], x2 in [-1.62620802141,5.79555495773]
%
%
%   Input: x is a 2-dimensional vector
%   Output: f is a 2-dimensional vector with the function values

% Parameters
pi = 4*atan(1);

% Variables y
y = zeros(2,1);
y(1) = cos(pi/12)*x(1) - sin(pi/12)*x(2);
y(2) = sin(pi/12)*x(1) + cos(pi/12)*x(2);

% Objective function 1
f1 = y(1);

% Objective function 2
f2 = sqrt(2*pi) - sqrt(abs(y(1))) + 2*abs(y(2) - 3*cos(y(1)) - 3)^(1/3);

% Vector of objective functions
f = [f1; f2];

% This problem has no inequality constraints
% The bound constraints are handled by the optimization algorithm

% Note: the constraints are
% 6*sin(pi/12) <= x(1) <= 6*sin(pi/12) + 2*pi*cos(pi/12)
% -2*pi*sin(pi/12) <= x(2) <= 6*cos(pi/12)

end

