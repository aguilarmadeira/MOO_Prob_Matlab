function varargout = SK1(varargin)
%SK1  SK1 (n=1, m=2) test problem (heterogeneous WORK-space wrapper).
%
% INPUT SPACE (SOBOL_DIGIT_OSCILLATORY HETEROGENEITY):
%
%   x1   ∈ [-8.51474e+06, 8.51474e+06 ]   (range: 1.70295e+07 )
%
% Effective contrast ratio (max scale factor / min scale factor): 1
%
% Pareto information:
%   Pareto front: KNOWN (mixed)
%   PF expression: f1 = x^4 + 3*x^3 - 10*x^2 - 10*x - 10, f2 = -x^4/2 - 2*x^3 - 10*x^2 + 10*x - 5, with x in the Pareto set
%   Ideal point: [-76.0748 -7905]
%   Nadir point: [11890 -149.971]
%   Pareto set: x in [-8.25456132733008,-3.48026848037364] U [6.66909023052447,10]
%   (Pareto set given in the original coordinates: x = info.to_working(x_orig) gives the point of this file)
%
% USAGE:
%   F = SK1(x)            % Evaluate objectives at point x (nD vector)
%   [lb, ub] = SK1('bounds')  % Get bounds
%   info = SK1()          % Get complete problem information
%
% Reference:
%   J. F. A. Madeira,
%   MOO_Prob_Matlab: Continuous and mixed-variable MATLAB benchmark suites for multiobjective optimization,
%   2026. Zenodo, doi:10.5281/zenodo.20783713
%
nloc = 1;
mloc = 2;
lb_orig = -10;
ub_orig = 10;
lb_work = -8514735.318702016;
ub_work = 8514735.318702016;
scale_factors = 851473.5318702017;
contrast_ratio = 1;

if nargin == 0
    info.name = mfilename;
    info.problem = 'SK1';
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
    info.pf_type = 'mixed';
    info.pf_expression = 'f1 = x^4 + 3*x^3 - 10*x^2 - 10*x - 10, f2 = -x^4/2 - 2*x^3 - 10*x^2 + 10*x - 5, with x in the Pareto set';
    info.pareto_set_known = true;
    info.ps_expression = 'x in [-8.25456132733008,-3.48026848037364] U [6.66909023052447,10]';
    info.ideal_point = [-76.0747900996365;-7905];
    info.nadir_point = [11890;-149.971004300932];
    info.quality_indicators = {'HV','IGD','Purity','Spread'};
    info.reference_point_default = [13086.60747900996;625.531895268976];
    info.pareto_note = 'SK1: 1D problem; the three inner ends are rounded, and those at -8.25 and 6.67 give the same objective values. Ref: Huband et al. (2006).';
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
F = SK1_orig(x_orig);
varargout{1} = F(:);
return
end  % main wrapper function

% -------------------------------------------------------------------------
% Embedded original problem function (verbatim; only renamed to SK1_orig)
% -------------------------------------------------------------------------
function f = SK1_orig(x)
% SK1 function
%
%   As described by Huband et al. in "A review of multiobjective test problems
%   and a scalable test problem toolkit", IEEE Transactions on Evolutionary 
%   Computation 10(5): 477-506, 2006.
%
%   Example SK1, see the previous cited paper for the original reference.
%   Function f2 differs in the original and in the cited references. The herein 
%   codification follows the original reference.
%
%   In the above paper/papers the variables bounds were not set.
%   We considered -10<=x<=10.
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
%   Bounds: x1 in [-10,10]
%
%
%   Input: x is a scalar variable
%   Output: f is a 2-dimensional vector with the function values

% Note: this is originally a maximization problem, 
% but to stay consistent with the interface of the DMS collection
% it is converted to minimization by multiplying by -1.

% Objective function 1
f1 = -(-x^4 - 3*x^3 + 10*x^2 + 10*x + 10);

% Objective function 2
f2 = -(0.5*x^4 + 2*x^3 + 10*x^2 - 10*x + 5);

% Vector of objective functions
f = [f1; f2];

% This problem has no inequality constraints

end

