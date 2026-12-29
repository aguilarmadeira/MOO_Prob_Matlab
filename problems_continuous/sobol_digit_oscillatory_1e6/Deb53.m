function varargout = Deb53(varargin)
%DEB53  Deb53 (n=2, m=2) test problem (heterogeneous WORK-space wrapper).
%
% INPUT SPACE (SOBOL_DIGIT_OSCILLATORY HETEROGENEITY):
%
%   x1   ∈ [0           , 189980      ]   (range: 189980      )
%   x2   ∈ [0           , 622.648     ]   (range: 622.648     )
%
% Effective contrast ratio (max scale factor / min scale factor): 305.1159052449444
%
% Pareto information:
%   Pareto front: KNOWN (concave)
%   PF expression: f2 = 1 - f1^4, f1 in [0.324228157931677,1], on g=1 (x2=0.2)
%   Ideal point: [0.324228 0]
%   Nadir point: [1 0.988949]
%   Pareto set: x1 in [0,1], x2 = 0.2
%   (Pareto set given in the original coordinates: x = info.to_working(x_orig) gives the point of this file)
%
% USAGE:
%   F = Deb53(x)            % Evaluate objectives at point x (nD vector)
%   [lb, ub] = Deb53('bounds')  % Get bounds
%   info = Deb53()          % Get complete problem information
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
ub_work = [189979.8841294762;622.6482489562844];
scale_factors = [189979.8841294762;622.6482489562844];
contrast_ratio = 305.1159052449444;

if nargin == 0
    info.name = mfilename;
    info.problem = 'Deb53';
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
    info.pf_expression = 'f2 = 1 - f1^4, f1 in [0.324228157931677,1], on g=1 (x2=0.2)';
    info.pareto_set_known = true;
    info.ps_expression = 'x1 in [0,1], x2 = 0.2';
    info.ideal_point = [0.324228157931677;0];
    info.nadir_point = [1;0.9889489659860762];
    info.quality_indicators = {'HV','IGD','Purity','Spread'};
    info.reference_point_default = [1.067577184206832;1.087843862584684];
    info.pareto_note = 'Deb53: Concave connected PF with non-uniform density; the smallest f1, 0.324228157931677, was computed numerically. Ref: Deb (1999).';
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
F = Deb53_orig(x_orig);
varargout{1} = F(:);
return
end  % main wrapper function

% -------------------------------------------------------------------------
% Embedded original problem function (verbatim; only renamed to Deb53_orig)
% -------------------------------------------------------------------------
function f = Deb53_orig(x)
%###############################################################################
%
%   As described by K. Deb in "Multi-objective Genetic Algorithms: Problem
%   Difficulties and Construction of Test Problems", Evolutionary Computation 
%   7(3): 205-230, 1999.
%
%   Section 5.3 (Non-uniformly Represented Pareto-optimal Front).
%
%   We considered 0.0 <= x[i] <= 1.0, i=1,2. The function f1 corresponds
%   to equation (16) and gx to equation (10).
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
% - Number of variables: 2
% - Number of objectives: 2
%   Bounds: x1 in [0,1], x2 in [0,1]
%
%

M = 2; % Number of objectives (fixed)

% Check dimension
n = length(x);
if n ~= 2
    error('Deb53 requires exactly 2 variables, %d provided', n);
end

% Ensure x is a column vector
x = x(:);

% Parameters
gamma = 1.0;
beta = 1.0;
alpha = 4;

% Initialize objectives
f = zeros(M, 1);

% Function f1
ff1 = 1 - exp(-4*x(1)) * sin(5*pi*x(1))^4;

% g function
if x(2) <= 0.4
    gx = 4 - 3*exp(-((x(2)-0.2)/0.02)^2);
else
    gx = 4 - 2*exp(-((x(2)-0.7)/0.2)^2);
end

% h function
if ff1 < beta*gx
    h = 1 - (ff1/(beta*gx))^alpha;
else
    h = 0;
end

% Objective functions
f(1) = ff1;
f(2) = gx * h;

end

