function varargout = DPAM1(varargin)
%DPAM1  DPAM1 (n=10, m=2) test problem (heterogeneous WORK-space wrapper).
%
% INPUT SPACE (SOBOL_DIGIT_OSCILLATORY HETEROGENEITY):
%
%   x1   ∈ [-162934     , 162934      ]   (range: 325867      )
%   x2   ∈ [-19.295     , 19.295      ]   (range: 38.5899     )
%   x3   ∈ [-282208     , 282208      ]   (range: 564416      )
%   x4   ∈ [-124539     , 124539      ]   (range: 249078      )
%   x5   ∈ [-222352     , 222352      ]   (range: 444704      )
%   x6   ∈ [-46.5353    , 46.5353     ]   (range: 93.0706     )
%   x7   ∈ [-233.904    , 233.904     ]   (range: 467.807     )
%   x8   ∈ [-109579     , 109579      ]   (range: 219159      )
%   x9   ∈ [-183497     , 183497      ]   (range: 366994      )
%   x10  ∈ [-8.12366    , 8.12366     ]   (range: 16.2473     )
%
% Effective contrast ratio (max scale factor / min scale factor): 34739.01742911326
%
% Pareto information:
%   Pareto front: KNOWN (mixed)
%   PF expression: f2 = g*exp(-f1/g), f1 in [-0.3648948,0.309656881298696]; g = 1 if |f1| <= 0.309625395173143, else g = 11 + z^2 - 10*cos(4*pi*z) with z = 0.968912*c - 0.0742212 and c = (|f1| - 0.2906736)/0.247404
%   Ideal point: [-0.364895 0.73371]
%   Nadir point: [0.309657 20.5395]
%   Pareto set: x_i = 0 for i not in {1,3}; (x1,x3) = f1*(0.968912,0.247404)/0.99999920296 if |f1| <= 0.309625395173143, else x1 = 0.3*sign(f1), x3 = c*sign(f1)
%   (Pareto set given in the original coordinates: x = info.to_working(x_orig) gives the point of this file)
%
% Centre shift (since 1.1.0, positions of 1.2.0):
%   The centre of the box is not Pareto optimal. Working coordinates are mapped to x_orig by an increasing
%   piecewise-affine bijection that sends the fraction tk_i of the range to its midpoint; the Pareto front is
%   unchanged. tk = 0.351173 0.316999 0.623266 0.762372 0.768935 0.689660 0.427045 0.244882 0.436497 0.295857
%
% USAGE:
%   F = DPAM1(x)            % Evaluate objectives at point x (nD vector)
%   [lb, ub] = DPAM1('bounds')  % Get bounds
%   info = DPAM1()          % Get complete problem information
%
% Reference:
%   J. F. A. Madeira,
%   MOO_Prob_Matlab: Continuous and mixed-variable MATLAB benchmark suites for multiobjective optimization,
%   2026. Zenodo, doi:10.5281/zenodo.20783713
%
nloc = 10;
mloc = 2;
lb_orig = [-0.3;-0.3;-0.3;-0.3;-0.3;-0.3;-0.3;-0.3;-0.3;-0.3];
ub_orig = [0.3;0.3;0.3;0.3;0.3;0.3;0.3;0.3;0.3;0.3];
lb_work = [-162933.6769390928;-19.294951038847;-282208.0602775167;-124539.1861697211;-222352.2116482971;-46.53529539221189;-233.9036121103202;-109579.3443146156;-183497.170062012;-8.123662704432464];
ub_work = [162933.6769390928;19.294951038847;282208.0602775167;124539.1861697211;222352.2116482971;46.53529539221189;233.9036121103202;109579.3443146156;183497.170062012;8.123662704432464];
scale_factors = [543112.2564636428;64.31650346282333;940693.534258389;415130.6205657371;741174.038827657;155.117651307373;779.6787070344008;365264.4810487186;611657.2335400401;27.07887568144154];
contrast_ratio = 34739.01742911326;
centre_knots = [0.351173;0.316999;0.623266;0.762372;0.768935;0.689660;0.427045;0.244882;0.436497;0.295857];   % see centre_shift

if nargin == 0
    info.name = mfilename;
    info.problem = 'DPAM1';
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
    info.pf_expression = 'f2 = g*exp(-f1/g), f1 in [-0.3648948,0.309656881298696]; g = 1 if |f1| <= 0.309625395173143, else g = 11 + z^2 - 10*cos(4*pi*z) with z = 0.968912*c - 0.0742212 and c = (|f1| - 0.2906736)/0.247404';
    info.pareto_set_known = true;
    info.ps_expression = 'x_i = 0 for i not in {1,3}; (x1,x3) = f1*(0.968912,0.247404)/0.99999920296 if |f1| <= 0.309625395173143, else x1 = 0.3*sign(f1), x3 = c*sign(f1)';
    info.ideal_point = [-0.3648948;0.733710209475105];
    info.nadir_point = [0.309656881298696;20.5395367359787];
    info.quality_indicators = {'HV','IGD','Purity','Spread'};
    info.reference_point_default = [0.3771120494285656;22.52011938862906];
    info.pareto_note = 'DPAM1: The two end branches exist because of the bounds; the numbers with 15 digits are rounded. Ref: Huband et al. (2006).';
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
F = DPAM1_orig(x_orig);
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
% Embedded original problem function (verbatim; only renamed to DPAM1_orig)
% -------------------------------------------------------------------------
function f = DPAM1_orig(x)
%###############################################################################
%
%   As described by Huband et al. in "A review of multiobjective test problems
%   and a scalable test problem toolkit", IEEE Transactions on Evolutionary 
%   Computation 10(5): 477-506, 2006.
%
%   Example DPAM1, see the previous cited paper for the original reference.
%
%   In the above paper/papers the number of variables
%   was left undefined. We selected n=10 as default.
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
% - Number of variables: 10 (fixed)
% - Number of objectives: 2 (fixed)
%   Bounds: x1 in [-0.3,0.3], x2 in [-0.3,0.3], x3 in [-0.3,0.3], x4 in [-0.3,0.3], x5 in [-0.3,0.3], x6 in [-0.3,0.3], x7 in [-0.3,0.3], x8 in [-0.3,0.3], x9 in [-0.3,0.3], x10 in [-0.3,0.3]
%
%

% Check dimension
n = length(x);
if n ~= 10
    error('DPAM1 requires exactly 10 variables, %d provided', n);
end

% Ensure x is a column vector
x = x(:);

% Define rotation matrix A (sparse, mostly identity)
A = eye(10);
A(1,1) = 0.968912;
A(1,3) = 0.247404;
A(3,1) = -0.247404;
A(3,3) = 0.968912;

% Transform variables
y = A * x;

% Calculate g(x)
sum_term = 0;
for i = 2:n
    sum_term = sum_term + (y(i)^2 - 10*cos(4*pi*y(i)));
end
gx = 1 + 10*(n-1) + sum_term;

% Objective functions
f = zeros(2, 1);
f(1) = y(1);
f(2) = gx * exp(-y(1)/gx);

end

