function varargout = MOP6(varargin)
%MOP6  MOP6 (n=2, m=2) test problem (heterogeneous WORK-space wrapper).
%
% INPUT SPACE (SOBOL_DIGIT_OSCILLATORY HETEROGENEITY):
%
%   x1   ∈ [0           , 525571      ]   (range: 525571      )
%   x2   ∈ [0           , 169501      ]   (range: 169501      )
%
% Effective contrast ratio (max scale factor / min scale factor): 3.100688667660962
%
% Pareto information:
%   Pareto front: KNOWN (disconnected)
%   PF expression: f2 = 1 - f1^2 - f1*sin(8*pi*f1), f1 in [0,0.0831219278378757] U (0.252428099653012,0.320559014873673] U (0.512186334126242,0.56844240580605] U (0.765933472845096,0.817600685768608] (4 segments), on g=1 (x2=0)
%   Ideal point: [0 -0.479363]
%   Nadir point: [0.817601 1]
%   Pareto set: x1 in [0,0.0831219278378757] U (0.252428099653012,0.320559014873673] U (0.512186334126242,0.56844240580605] U (0.765933472845096,0.817600685768608], x2 = 0
%   (Pareto set given in the original coordinates: x = info.to_working(x_orig) gives the point of this file)
%
% USAGE:
%   F = MOP6(x)            % Evaluate objectives at point x (nD vector)
%   [lb, ub] = MOP6('bounds')  % Get bounds
%   info = MOP6()          % Get complete problem information
%
% Reference:
%   J. F. A. Madeira,
%   MOO_Prob_Matlab: Continuous and mixed-variable MATLAB benchmark suites for multiobjective optimization,
%   2026. Zenodo, doi:10.5281/zenodo.20783713
%
nloc = 2;
mloc = 2;
lb_orig = [0;0];
ub_orig = [1;1];
lb_work = [0;0];
ub_work = [525570.8274639909;169501.3217371678];
scale_factors = [525570.8274639909;169501.3217371678];
contrast_ratio = 3.100688667660962;

if nargin == 0
    info.name = mfilename;
    info.problem = 'MOP6';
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
    info.pf_expression = 'f2 = 1 - f1^2 - f1*sin(8*pi*f1), f1 in [0,0.0831219278378757] U (0.252428099653012,0.320559014873673] U (0.512186334126242,0.56844240580605] U (0.765933472845096,0.817600685768608] (4 segments), on g=1 (x2=0)';
    info.pareto_set_known = true;
    info.ps_expression = 'x1 in [0,0.0831219278378757] U (0.252428099653012,0.320559014873673] U (0.512186334126242,0.56844240580605] U (0.765933472845096,0.817600685768608], x2 = 0';
    info.ideal_point = [0;-0.4793626369844668];
    info.nadir_point = [0.8176006857686078;1];
    info.quality_indicators = {'HV','IGD','Purity','Spread'};
    info.reference_point_default = [0.899360754345468;1.147936263698447];
    info.pareto_note = 'MOP6: Same function and box as Deb513. Disconnected PF (4 segments); segment limits, ideal and nadir points computed numerically. Ref: Deb (1999).';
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
F = MOP6_orig(x_orig);
varargout{1} = F(:);
return
end  % main wrapper function

% -------------------------------------------------------------------------
% Embedded original problem function (verbatim; only renamed to MOP6_orig)
% -------------------------------------------------------------------------
function f = MOP6_orig(x)
% MOP6 function
%
%   As described by Huband et al. in "A review of multiobjective test problems
%   and a scalable test problem toolkit", IEEE Transactions on Evolutionary 
%   Computation 10(5): 477-506, 2006.
%
%   Example MOP6, Van Veldhuizen's test suite.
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
%   Bounds: x1 in [0,1], x2 in [0,1]
%
%
%   Input: x is a 2-dimensional vector
%   Output: f is a 2-dimensional vector with the function values

% Parameters
pi = 4*atan(1);

% Objective function 1
f1 = x(1);

% Objective function 2
f2 = (1 + 10*x(2)) * (1 - (x(1)/(1 + 10*x(2)))^2 - (x(1)/(1 + 10*x(2))) * sin(8*pi*x(1)));

% Vector of objective functions
f = [f1; f2];

% This problem has no inequality constraints

end

