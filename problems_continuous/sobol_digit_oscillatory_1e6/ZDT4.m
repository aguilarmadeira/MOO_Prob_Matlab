function varargout = ZDT4(varargin)
%ZDT4  ZDT4 (n=10, m=2) test problem (heterogeneous WORK-space wrapper).
%
% INPUT SPACE (SOBOL_DIGIT_OSCILLATORY HETEROGENEITY):
%
%   x1   ∈ [0           , 414096      ]   (range: 414096      )
%   x2   ∈ [-4.51104e+06, 4.51104e+06 ]   (range: 9.02209e+06 )
%   x3   ∈ [-990.42     , 990.42      ]   (range: 1980.84     )
%   x4   ∈ [-3.70567e+06, 3.70567e+06 ]   (range: 7.41134e+06 )
%   x5   ∈ [-1.63891e+06, 1.63891e+06 ]   (range: 3.27782e+06 )
%   x6   ∈ [-4309.05    , 4309.05     ]   (range: 8618.09     )
%   x7   ∈ [-178760     , 178760      ]   (range: 357521      )
%   x8   ∈ [-2654.69    , 2654.69     ]   (range: 5309.38     )
%   x9   ∈ [-2431.27    , 2431.27     ]   (range: 4862.54     )
%   x10  ∈ [-4755.07    , 4755.07     ]   (range: 9510.14     )
%
% Effective contrast ratio (max scale factor / min scale factor): 4554.676537233938
%
% Pareto information:
%   Pareto front: KNOWN (convex)
%   PF expression: f2 = 1 - sqrt(f1), f1 in [0,1]
%   Ideal point: [0 0]
%   Nadir point: [1 1]
%   Pareto set: x1 in [0,1], x_i = 0 for i = 2..n
%   (Pareto set given in the original coordinates: x = info.to_working(x_orig) gives the point of this file)
%
% Centre shift (since 1.1.0, positions of 1.2.0):
%   The centre of the box is not Pareto optimal. Working coordinates are mapped to x_orig by an increasing
%   piecewise-affine bijection that sends the fraction tk_i of the range to its midpoint; the Pareto front is
%   unchanged. tk = - 0.568325 0.361437 0.557674 0.257571 0.316033 0.385522 0.536961 0.709134 0.484999
%
% USAGE:
%   F = ZDT4(x)            % Evaluate objectives at point x (nD vector)
%   [lb, ub] = ZDT4('bounds')  % Get bounds
%   info = ZDT4()          % Get complete problem information
%
% Reference:
%   J. F. A. Madeira,
%   MOO_Prob_Matlab: Continuous and mixed-variable MATLAB benchmark suites for multiobjective optimization,
%   2026. Zenodo, doi:10.5281/zenodo.20783713
%
nloc = 10;
mloc = 2;
lb_orig = [0;-5;-5;-5;-5;-5;-5;-5;-5;-5];
ub_orig = [1;5;5;5;5;5;5;5;5;5];
lb_work = [0;-4511042.867142761;-990.4200287914023;-3705672.049682664;-1638912.039612776;-4309.045741554094;-178760.3101976933;-2654.691179442443;-2431.267524051668;-4755.069297439307];
ub_work = [414095.8442152329;4511042.867142761;990.4200287914023;3705672.049682664;1638912.039612776;4309.045741554094;178760.3101976933;2654.691179442443;2431.267524051668;4755.069297439307];
scale_factors = [414095.8442152329;902208.5734285521;198.0840057582805;741134.4099365327;327782.4079225552;861.8091483108188;35752.06203953866;530.9382358884886;486.2535048103337;951.0138594878614];
contrast_ratio = 4554.676537233938;
centre_knots = [NaN;0.568325;0.361437;0.557674;0.257571;0.316033;0.385522;0.536961;0.709134;0.484999];   % see centre_shift

if nargin == 0
    info.name = mfilename;
    info.problem = 'ZDT4';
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
    info.pf_expression = 'f2 = 1 - sqrt(f1), f1 in [0,1]';
    info.pareto_set_known = true;
    info.ps_expression = 'x1 in [0,1], x_i = 0 for i = 2..n';
    info.ideal_point = [0;0];
    info.nadir_point = [1;1];
    info.quality_indicators = {'HV','IGD','Purity','Spread'};
    info.reference_point_default = [1.1;1.1];
    info.pareto_note = 'ZDT4: Same PF as ZDT1; multimodal landscape (21^9 local fronts). Ref: Zitzler et al. (2000).';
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
    error('Input x must have 10 components.');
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
F = ZDT4_orig(x_orig);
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
% Embedded original problem function (verbatim; only renamed to ZDT4_orig)
% -------------------------------------------------------------------------
function f = ZDT4_orig(x)
% ZDT4 function
%
%   As described by E. Zitzler, K. Deb, and L. Thiele in "Comparison of
%   Multiobjective Evolutionary Algorithms: Empirical Results", Evolutionary 
%   Computation 8(2): 173-195, 2000
%
%   Example T4.
%
%   This file is part of a collection of problems developed for
%   derivative-free multiobjective optimization in
%   A. L. Custódio, J. F. A. Madeira, A. I. F. Vaz, and L. N. Vicente,
%   Direct Multisearch for Multiobjective Optimization, 2011.
%
%   Written by the authors in June 1, 2010.
%   Adapted to MATLAB format in November 2025.
%
%   Input: x is a m-dimensional vector, where m = 10
%
%   Problem characteristics:
%   m = 10 variables; 2 objectives.
%   Variable x1 in [0,1]; variables x2..x10 in [-5,5].
%   Bounds: x1 in [0,1], x2 in [-5,5], x3 in [-5,5], x4 in [-5,5], x5 in [-5,5], x6 in [-5,5], x7 in [-5,5], x8 in [-5,5], x9 in [-5,5], x10 in [-5,5]
%
%   Output: f is a 2-dimensional vector with the function values
%          handled by the optimization algorithm)

% Parameters
m = 10;
pi = 4*atan(1);

% Objective function 1
f1 = x(1);

% Calculate g(x) - Multimodal with many local optima
gx = 1 + 10*(m-1) + sum(x(2:m).^2 - 10*cos(4*pi*x(2:m)));

% Calculate h - Similar to ZDT1
h = 1 - sqrt(f1/gx);

% Objective function 2
f2 = gx * h;

% Vector of objective functions
f = [f1; f2];


% Note that this problem has different bounds:
% 0 <= x(1) <= 1
% -5 <= x(i) <= 5 for i=2,...,m

end

