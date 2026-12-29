function varargout = LRS1(varargin)
%LRS1  LRS1 (n=2, m=2) test problem (heterogeneous WORK-space wrapper).
%
% INPUT SPACE (SOBOL_DIGIT_OSCILLATORY HETEROGENEITY):
%
%   x1   ∈ [-4.90634e+07, 4.90634e+07 ]   (range: 9.81269e+07 )
%   x2   ∈ [-1.29796e+07, 1.29796e+07 ]   (range: 2.59593e+07 )
%
% Effective contrast ratio (max scale factor / min scale factor): 3.780030407593507
%
% Pareto information:
%   Pareto front: KNOWN (convex)
%   PF expression: sqrt(f1) + sqrt(f2) = 2, f1 in [0,4]
%   Ideal point: [0 0]
%   Nadir point: [4 4]
%   Pareto set: x1 in [-2,0], x2 = 0
%   (Pareto set given in the original coordinates: x = info.to_working(x_orig) gives the point of this file)
%
% Centre shift (since 1.1.0, positions of 1.2.0):
%   The centre of the box is not Pareto optimal. Working coordinates are mapped to x_orig by an increasing
%   piecewise-affine bijection that sends the fraction tk_i of the range to its midpoint; the Pareto front is
%   unchanged. tk = 0.273603 0.269661
%
% USAGE:
%   F = LRS1(x)            % Evaluate objectives at point x (nD vector)
%   [lb, ub] = LRS1('bounds')  % Get bounds
%   info = LRS1()          % Get complete problem information
%
% Reference:
%   J. F. A. Madeira,
%   MOO_Prob_Matlab: Continuous and mixed-variable MATLAB benchmark suites for multiobjective optimization,
%   2026. Zenodo, doi:10.5281/zenodo.20783713
%
nloc = 2;
mloc = 2;
lb_orig = [-50;-50];
ub_orig = [50;50];
lb_work = [-49063437.12875993;-12979640.85955471];
ub_work = [49063437.12875993;12979640.85955471];
scale_factors = [981268.7425751985;259592.8171910942];
contrast_ratio = 3.780030407593507;
centre_knots = [0.273603;0.269661];   % see centre_shift

if nargin == 0
    info.name = mfilename;
    info.problem = 'LRS1';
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
    info.pf_expression = 'sqrt(f1) + sqrt(f2) = 2, f1 in [0,4]';
    info.pareto_set_known = true;
    info.ps_expression = 'x1 in [-2,0], x2 = 0';
    info.ideal_point = [0;0];
    info.nadir_point = [4;4];
    info.quality_indicators = {'HV','IGD','Purity','Spread'};
    info.reference_point_default = [4.4;4.4];
    info.pareto_note = 'LRS1: The Pareto set is the segment between the two minimisers. Ref: Huband et al. (2006).';
    info.mapping = 't=(x-lb_work)./(ub_work-lb_work); t=max(0,min(1,t)); t=centre_shift(t,centre_knots); x_orig=lb_orig+t.*(ub_orig-lb_orig)';
    info.centre_knots = centre_knots;
    info.to_original = @(x) lb_orig(:) + centre_shift(max(0, min(1, (x(:) - lb_work(:))./(ub_work(:) - lb_work(:)))), centre_knots).*(ub_orig(:) - lb_orig(:));   % x_orig of a point x of this file
    info.to_working = @(x_orig) lb_work(:) + centre_shift_inverse((x_orig(:) - lb_orig(:))./(ub_orig(:) - lb_orig(:)), centre_knots).*(ub_work(:) - lb_work(:));   % the inverse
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
t = centre_shift(t, centre_knots);
x_orig = lb_orig + t.*(ub_orig - lb_orig);
F = LRS1_orig(x_orig);
varargout{1} = F(:);
return
end  % main wrapper function

function u = centre_shift(t, tk)
% Coordinate-wise increasing piecewise-affine bijection of [0,1] with T(0) = 0, T(tk) = 1/2, T(1) = 1
% (identity where tk is NaN). It moves the optimum away from the centre and keeps the Pareto front.
u = t;
for i = 1:numel(t)
    if isnan(tk(i)), continue; end
    if t(i) <= tk(i)
        u(i) = 0.5*(t(i)/tk(i));
    else
        u(i) = 1 - 0.5*((1 - t(i))/(1 - tk(i)));
    end
end
end

function t = centre_shift_inverse(u, tk)
% Inverse of centre_shift: fraction of the original interval -> fraction of the working interval.
t = u;
for i = 1:numel(u)
    if isnan(tk(i)), continue; end
    if u(i) <= 0.5
        t(i) = 2*u(i)*tk(i);
    else
        t(i) = 1 - 2*(1 - u(i))*(1 - tk(i));
    end
end
end

% -------------------------------------------------------------------------
% Embedded original problem function (verbatim; only renamed to LRS1_orig)
% -------------------------------------------------------------------------
function f = LRS1_orig(x)
% LRS1 function
%
%   As described by Huband et al. in "A review of multiobjective test problems
%   and a scalable test problem toolkit", IEEE Transactions on Evolutionary 
%   Computation 10(5): 477-506, 2006.
%
%   Example LRS1, see the previous cited paper for the original reference.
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
%   Bounds: x1 in [-50,50], x2 in [-50,50]
%
%
%   Input: x is a 2-dimensional vector
%   Output: f is a 2-dimensional vector with the function values

% Objective function 1
f1 = x(1)^2 + x(2)^2;

% Objective function 2
f2 = (x(1)+2)^2 + x(2)^2;

% Vector of objective functions
f = [f1; f2];

% This problem has no inequality constraints
% The bound constraints are handled by the optimization algorithm

end

