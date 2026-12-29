function varargout = DG01(varargin)
%DG01  DG01 (n=1, m=2) test problem (heterogeneous WORK-space wrapper).
%
% INPUT SPACE (SOBOL_DIGIT_OSCILLATORY HETEROGENEITY):
%
%   x1   ∈ [-1923.84    , 2500.99     ]   (range: 4424.83     )
%
% Effective contrast ratio (max scale factor / min scale factor): 1
%
% Pareto information:
%   Pareto front: KNOWN (convex)
%   PF expression: f2 = f1*cos(0.7) - sin(0.7)*sqrt(1-f1^2), f1 in [-1,-cos(0.7)]
%   Ideal point: [-1 -1]
%   Nadir point: [-0.764842 -0.764842]
%   Pareto set: x in [-pi/2-0.7+2*k*pi,-pi/2+2*k*pi], k = -1, 0, 1, 2
%   (Pareto set given in the original coordinates: x = info.to_working(x_orig) gives the point of this file)
%
% USAGE:
%   F = DG01(x)            % Evaluate objectives at point x (nD vector)
%   [lb, ub] = DG01('bounds')  % Get bounds
%   info = DG01()          % Get complete problem information
%
% Reference:
%   J. F. A. Madeira,
%   MOO_Prob_Matlab: Continuous and mixed-variable MATLAB benchmark suites for multiobjective optimization,
%   2026. Zenodo, doi:10.5281/zenodo.20783713
%
nloc = 1;
mloc = 2;
lb_orig = -10;
ub_orig = 13;
lb_work = -1923.840374781229;
ub_work = 2500.992487215598;
scale_factors = 192.384037478123;
contrast_ratio = 1;

if nargin == 0
    info.name = mfilename;
    info.problem = 'DG01';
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
    info.pf_expression = 'f2 = f1*cos(0.7) - sin(0.7)*sqrt(1-f1^2), f1 in [-1,-cos(0.7)]';
    info.pareto_set_known = true;
    info.ps_expression = 'x in [-pi/2-0.7+2*k*pi,-pi/2+2*k*pi], k = -1, 0, 1, 2';
    info.ideal_point = [-1;-1];
    info.nadir_point = [-0.7648421872844885;-0.7648421872844885];
    info.quality_indicators = {'HV','IGD','Purity','Spread'};
    info.reference_point_default = [-0.741326406012937;-0.741326406012937];
    info.pareto_note = 'DG01: 1D problem; the four intervals give the same front. Ref: Huband et al. (2006).';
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
F = DG01_orig(x_orig);
varargout{1} = F(:);
return
end  % main wrapper function

% -------------------------------------------------------------------------
% Embedded original problem function (verbatim; only renamed to DG01_orig)
% -------------------------------------------------------------------------
function f = DG01_orig(x)
%###############################################################################
%
%   As described by Huband et al. in "A review of multiobjective test problems
%   and a scalable test problem toolkit", IEEE Transactions on Evolutionary 
%   Computation 10(5): 477-506, 2006.
%
%   Example DG01, See the previous cited paper for the original reference.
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
% - Number of variables: 1 (fixed)
% - Number of objectives: 2 (fixed)
%   Bounds: x1 in [-10,13]
%
%

% Check dimension
n = length(x);
if n ~= 1
    error('DG01 requires exactly 1 variable, %d provided', n);
end

% Ensure x is a scalar
x = x(1);

% Objective functions
f = zeros(2, 1);
f(1) = sin(x);
f(2) = sin(x + 0.7);

end

