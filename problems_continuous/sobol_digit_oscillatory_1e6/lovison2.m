function varargout = lovison2(varargin)
%LOVISON2  lovison2 (n=2, m=2) test problem (heterogeneous WORK-space wrapper).
%
% INPUT SPACE (SOBOL_DIGIT_OSCILLATORY HETEROGENEITY):
%
%   x1   ∈ [-357.18     , 0           ]   (range: 357.18      )
%   x2   ∈ [-146437     , 146437      ]   (range: 292875      )
%
% Effective contrast ratio (max scale factor / min scale factor): 409.9815193870561
%
% Pareto information:
%   Pareto front: KNOWN (concave)
%   PF expression: f2 = -f1 for f1 in [-1/2,-1/4]; f2 = -2*f1 - 1/4 for f1 in [-1/4,1/2]
%   Ideal point: [-0.5 -1.25]
%   Nadir point: [0.5 0.5]
%   Pareto set: x1 = 0, x2 in [-1/2,-1/4]; and x1 = -1/2, x2 in [-1/4,1/2]
%   (Pareto set given in the original coordinates: x = info.to_working(x_orig) gives the point of this file)
%
% USAGE:
%   F = lovison2(x)            % Evaluate objectives at point x (nD vector)
%   [lb, ub] = lovison2('bounds')  % Get bounds
%   info = lovison2()          % Get complete problem information
%
% Reference:
%   J. F. A. Madeira,
%   MOO_Prob_Matlab: Continuous and mixed-variable MATLAB benchmark suites for multiobjective optimization,
%   2026. Zenodo, doi:10.5281/zenodo.20783713
%
nloc = 2;
mloc = 2;
lb_orig = [-0.5;-0.5];
ub_orig = [0;0.5];
lb_work = [-357.1802231545697;-146437.2905839182];
ub_work = [0;146437.2905839182];
scale_factors = [714.3604463091394;292874.5811678365];
contrast_ratio = 409.9815193870561;

if nargin == 0
    info.name = mfilename;
    info.problem = 'lovison2';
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
    info.pf_expression = 'f2 = -f1 for f1 in [-1/2,-1/4]; f2 = -2*f1 - 1/4 for f1 in [-1/4,1/2]';
    info.pareto_set_known = true;
    info.ps_expression = 'x1 = 0, x2 in [-1/2,-1/4]; and x1 = -1/2, x2 in [-1/4,1/2]';
    info.ideal_point = [-0.5;-1.25];
    info.nadir_point = [0.5;0.5];
    info.quality_indicators = {'HV','IGD','Purity','Spread'};
    info.reference_point_default = [0.6;0.675];
    info.pareto_note = 'lovison2: f1 = x2, and for each x2 the smallest f2 is at x1 = -1/2 or x1 = 0. Ref: Lovison (2010).';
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
F = lovison2_orig(x_orig);
varargout{1} = F(:);
return
end  % main wrapper function

% -------------------------------------------------------------------------
% Embedded original problem function (verbatim; only renamed to lovison2_orig)
% -------------------------------------------------------------------------
function f = lovison2_orig(x)
% LOVISON2 function
%
%   As described by A. Lovison in "A synthetic approach to multiobjective
%   optimization", http://arxiv.org/abs/1002.0093v1. Published as "Singular
%   Continuation: Generating Piecewise Linear Approximations to Pareto Sets via
%   Global Analysis", SIAM J. Optim. 21(2): 463-490, 2011.
%
%   Example 2.
%
%   In the above paper/papers the variables bounds were not set.
%   We considered -0.5<=x[1]<=0 and -0.5<=x[2]<=0.5.
%
%   This file is part of a collection of problems developed for
%   derivative-free multiobjective optimization in
%   A. L. Custódio, J. F. A. Madeira, A. I. F. Vaz, and L. N. Vicente,
%   Direct Multisearch for Multiobjective Optimization, 2011.
%
%   Written by the authors in June 1, 2010.
%   Adapted to MATLAB format in November 2025.
%
%   Input: x is a 2-dimensional vector
%   Output: f is a 2-dimensional vector with the function values

% Note: this is originally a maximization problem, 
% but to stay consistent with the interface of the DMS collection
% it is converted to minimization by multiplying by -1.

% Objective function 1
%
%   Bounds: x1 in [-0.5,0], x2 in [-0.5,0.5]
%
f1 = -(-x(2));

% Objective function 2
f2 = -((x(2)-x(1)^3)/(x(1)+1));

% Vector of objective functions
f = [f1; f2];

% This problem has no inequality constraints
% The bound constraints are handled by the optimization algorithm

end

