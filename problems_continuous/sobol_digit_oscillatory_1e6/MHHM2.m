function varargout = MHHM2(varargin)
%MHHM2  MHHM2 (n=2, m=3) test problem (heterogeneous WORK-space wrapper).
%
% INPUT SPACE (SOBOL_DIGIT_OSCILLATORY HETEROGENEITY):
%
%   x1   ∈ [0           , 4.12374     ]   (range: 4.12374     )
%   x2   ∈ [0           , 797.966     ]   (range: 797.966     )
%
% Effective contrast ratio (max scale factor / min scale factor): 193.5052935439185
%
% Pareto information:
%   Pareto front: KNOWN (convex)
%   PF expression: f1 = (x1-0.8)^2 + (x2-0.6)^2, f2 = (x1-0.85)^2 + (x2-0.7)^2, f3 = (x1-0.9)^2 + (x2-0.6)^2, on the Pareto set
%   Ideal point: [0 0 0]
%   Nadir point: [0.0125 0.0125 0.0125]
%   Pareto set: the triangle with vertices (0.8,0.6), (0.85,0.7) and (0.9,0.6)
%   (Pareto set given in the original coordinates: x = info.to_working(x_orig) gives the point of this file)
%
% USAGE:
%   F = MHHM2(x)            % Evaluate objectives at point x (nD vector)
%   [lb, ub] = MHHM2('bounds')  % Get bounds
%   info = MHHM2()          % Get complete problem information
%
% Reference:
%   J. F. A. Madeira,
%   MOO_Prob_Matlab: Continuous and mixed-variable MATLAB benchmark suites for multiobjective optimization,
%   2026. Zenodo, doi:10.5281/zenodo.20783713
%
nloc = 2;
mloc = 3;
lb_orig = [0;0];
ub_orig = [1;1];
lb_work = [0;0];
ub_work = [4.12374133449999;797.9657774316108];
scale_factors = [4.12374133449999;797.9657774316108];
contrast_ratio = 193.5052935439185;

if nargin == 0
    info.name = mfilename;
    info.problem = 'MHHM2';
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
    info.pf_expression = 'f1 = (x1-0.8)^2 + (x2-0.6)^2, f2 = (x1-0.85)^2 + (x2-0.7)^2, f3 = (x1-0.9)^2 + (x2-0.6)^2, on the Pareto set';
    info.pareto_set_known = true;
    info.ps_expression = 'the triangle with vertices (0.8,0.6), (0.85,0.7) and (0.9,0.6)';
    info.ideal_point = [0;0;0];
    info.nadir_point = [0.0125;0.0125;0.0125];
    info.quality_indicators = {'HV','IGD','Purity','Spread'};
    info.reference_point_default = [0.01375;0.01375;0.01375];
    info.pareto_note = 'MHHM2: Tri-objective; the vertices of the Pareto set are the three minimisers. Ref: Huband et al. (2006).';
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
F = MHHM2_orig(x_orig);
varargout{1} = F(:);
return
end  % main wrapper function

% -------------------------------------------------------------------------
% Embedded original problem function (verbatim; only renamed to MHHM2_orig)
% -------------------------------------------------------------------------
function f = MHHM2_orig(x)
% MHHM2 function
%
%   As described by Huband et al. in "A review of multiobjective test problems
%   and a scalable test problem toolkit", IEEE Transactions on Evolutionary 
%   Computation 10(5): 477-506, 2006.
%
%   Example MHHM2, see the previous cited paper for the original reference.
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
%   Output: f is a 3-dimensional vector with the function values
%
% Problem characteristics:
% - Number of variables: 2 (fixed)
% - Number of objectives: 3 (fixed)
%   Bounds: x1 in [0,1], x2 in [0,1]
%

% Check dimension
n = length(x);
if n ~= 2
    error('MHHM2 requires exactly 2 variables, %d provided', n);
end

% Objective functions
f = zeros(3, 1);
f(1) = (x(1) - 0.8)^2 + (x(2) - 0.6)^2;
f(2) = (x(1) - 0.85)^2 + (x(2) - 0.7)^2;
f(3) = (x(1) - 0.9)^2 + (x(2) - 0.6)^2;

end

