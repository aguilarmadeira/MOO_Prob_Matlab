function varargout = LE1(varargin)
%LE1  LE1 (n=2, m=2) test problem (heterogeneous WORK-space wrapper).
%
% INPUT SPACE (SOBOL_DIGIT_OSCILLATORY HETEROGENEITY):
%
%   x1   ∈ [-3.94214e+06, 7.88428e+06 ]   (range: 1.18264e+07 )
%   x2   ∈ [-1.5322e+06 , 3.0644e+06  ]   (range: 4.5966e+06  )
%
% Effective contrast ratio (max scale factor / min scale factor): 2.572860332275264
%
% Pareto information:
%   Pareto front: KNOWN (concave)
%   PF expression: f1^4 + f2^2 = sqrt(1/2), f1 in [0,2^(-1/8)]
%   Ideal point: [0 0]
%   Nadir point: [0.917004 0.840896]
%   Pareto set: x1 = x2 = t, t in [0,0.5]
%   (Pareto set given in the original coordinates: x = info.to_working(x_orig) gives the point of this file)
%
% USAGE:
%   F = LE1(x)            % Evaluate objectives at point x (nD vector)
%   [lb, ub] = LE1('bounds')  % Get bounds
%   info = LE1()          % Get complete problem information
%
% Reference:
%   J. F. A. Madeira,
%   MOO_Prob_Matlab: Continuous and mixed-variable MATLAB benchmark suites for multiobjective optimization,
%   2026. Zenodo, doi:10.5281/zenodo.20783713
%
nloc = 2;
mloc = 2;
lb_orig = [-5;-5];
ub_orig = [10;10];
lb_work = [-3942139.77327685;-1532201.23293311];
ub_work = [7884279.546553699;3064402.465866219];
scale_factors = [788427.95465537;306440.2465866219];
contrast_ratio = 2.572860332275264;

if nargin == 0
    info.name = mfilename;
    info.problem = 'LE1';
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
    info.pf_type = 'concave';
    info.pf_expression = 'f1^4 + f2^2 = sqrt(1/2), f1 in [0,2^(-1/8)]';
    info.pareto_set_known = true;
    info.ps_expression = 'x1 = x2 = t, t in [0,0.5]';
    info.ideal_point = [0;0];
    info.nadir_point = [0.9170040432046712;0.8408964152537146];
    info.quality_indicators = {'HV','IGD','Purity','Spread'};
    info.reference_point_default = [1.008704447525138;0.924986056779086];
    info.pareto_note = 'LE1: f1 and f2 are increasing functions of the distances to (0,0) and to (0.5,0.5). Ref: Huband et al. (2006).';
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
F = LE1_orig(x_orig);
varargout{1} = F(:);
return
end  % main wrapper function

% -------------------------------------------------------------------------
% Embedded original problem function (verbatim; only renamed to LE1_orig)
% -------------------------------------------------------------------------
function f = LE1_orig(x)
% LE1 function
%
%   As described by Huband et al. in "A review of multiobjective test problems
%   and a scalable test problem toolkit", IEEE Transactions on Evolutionary 
%   Computation 10(5): 477-506, 2006.
%
%   Example LE1, see the previous cited paper for the original reference.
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
%   Bounds: x1 in [-5,10], x2 in [-5,10]
%
%
%   Input: x is a 2-dimensional vector
%   Output: f is a 2-dimensional vector with the function values

% Objective function 1
f1 = (x(1)^2 + x(2)^2)^0.125;

% Objective function 2
f2 = ((x(1)-0.5)^2 + (x(2)-0.5)^2)^0.25;

% Vector of objective functions
f = [f1; f2];

% This problem has no inequality constraints

end

