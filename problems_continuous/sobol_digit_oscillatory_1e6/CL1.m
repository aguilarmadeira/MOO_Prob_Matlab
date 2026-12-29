function varargout = CL1(varargin)
%CL1  CL1 (n=4, m=2) test problem (heterogeneous WORK-space wrapper).
%
% INPUT SPACE (SOBOL_DIGIT_OSCILLATORY HETEROGENEITY):
%
%   x1   ∈ [512.923     , 1538.77     ]   (range: 1025.85     )
%   x2   ∈ [501.673     , 1064.21     ]   (range: 562.536     )
%   x3   ∈ [1.20327e+06 , 2.55252e+06 ]   (range: 1.34925e+06 )
%   x4   ∈ [2.18202     , 6.54605     ]   (range: 4.36404     )
%
% Effective contrast ratio (max scale factor / min scale factor): 389932.5366152884
%
% Pareto information:
%   Pareto front: KNOWN (convex)
%   PF expression: f1 = 200*(2*x1 + sqrt(2)*x2 + sqrt(x3) + x4), f2 = 0.01*(2/x1 + 2*sqrt(2)/x2 - 2*sqrt(2)/x3 + 2/x4), on the Pareto set
%   Ideal point: [1237.84 0.00276142]
%   Nadir point: [2886.37 0.04]
%   Pareto set: x1 = max(1,s), x2 = min(3,max(sqrt(2),sqrt(2)*s)), x3 = sqrt(2), x4 = min(3,max(1,sqrt(2)*s)), s in [1/sqrt(2),3]
%   (Pareto set given in the original coordinates: x = info.to_working(x_orig) gives the point of this file)
%
% USAGE:
%   F = CL1(x)            % Evaluate objectives at point x (nD vector)
%   [lb, ub] = CL1('bounds')  % Get bounds
%   info = CL1()          % Get complete problem information
%
% Reference:
%   J. F. A. Madeira,
%   MOO_Prob_Matlab: Continuous and mixed-variable MATLAB benchmark suites for multiobjective optimization,
%   2026. Zenodo, doi:10.5281/zenodo.20783713
%
nloc = 4;
mloc = 2;
lb_orig = [1;1.414213562373095;1.414213562373095;1];
ub_orig = [3;3;3;3];
lb_work = [512.9229604018753;501.6725664540001;1203269.231192754;2.182018049468305];
ub_work = [1538.768881205626;1064.208221024647;2552519.49890856;6.546054148404915];
scale_factors = [512.9229604018753;354.7360736748823;850839.83296952;2.182018049468305];
contrast_ratio = 389932.5366152884;

if nargin == 0
    info.name = mfilename;
    info.problem = 'CL1';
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
    info.pf_expression = 'f1 = 200*(2*x1 + sqrt(2)*x2 + sqrt(x3) + x4), f2 = 0.01*(2/x1 + 2*sqrt(2)/x2 - 2*sqrt(2)/x3 + 2/x4), on the Pareto set';
    info.pareto_set_known = true;
    info.ps_expression = 'x1 = max(1,s), x2 = min(3,max(sqrt(2),sqrt(2)*s)), x3 = sqrt(2), x4 = min(3,max(1,sqrt(2)*s)), s in [1/sqrt(2),3]';
    info.ideal_point = [1237.841423000544;0.002761423749153967];
    info.nadir_point = [2886.369560424401;0.04];
    info.quality_indicators = {'HV','IGD','Purity','Spread'};
    info.reference_point_default = [3051.222374166787;0.0437238576250846];
    info.pareto_note = 'CL1: Four-bar truss, bound constraints only. x3 is at its lower limit. Ref: Cheng & Li (1999).';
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
    error('Input x must have 4 components.');
end
if any(isnan(x))
    error('Input x contains NaN.');
end
range = ub_work - lb_work;
range(range == 0) = 1;
t = (x - lb_work)./range;
t = max(0, min(1, t));
x_orig = lb_orig + t.*(ub_orig - lb_orig);
F = CL1_orig(x_orig);
varargout{1} = F(:);
return
end  % main wrapper function

% -------------------------------------------------------------------------
% Embedded original problem function (verbatim; only renamed to CL1_orig)
% -------------------------------------------------------------------------
function f = CL1_orig(x)
%###############################################################################
%
%   As described by F.Y. Cheng and X.S. Li, "Generalized center method for
%   multiobjective engineering optimization", Engineering Optimization,31:5,
%   641-661, 1999.
%
%   Example 2, four bar truss.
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
% - Number of variables: 4 (fixed)
% - Number of objectives: 2 (fixed)
%   Bounds: x1 in [1,3], x2 in [1.41421356237,3], x3 in [1.41421356237,3], x4 in [1,3]
%
%

% Check dimension
n = length(x);
if n ~= 4
    error('CL1 requires exactly 4 variables, %d provided', n);
end

% Ensure x is a column vector
x = x(:);

% Parameters
F = 10;
E = 2e5;
L = 200;
sigma = 10;

% Objective functions
f = zeros(2, 1);
f(1) = L * (2*x(1) + sqrt(2)*x(2) + sqrt(x(3)) + x(4));
f(2) = F*L/E * (2/x(1) + (2*sqrt(2))/x(2) - (2*sqrt(2))/x(3) + 2/x(4));

end

