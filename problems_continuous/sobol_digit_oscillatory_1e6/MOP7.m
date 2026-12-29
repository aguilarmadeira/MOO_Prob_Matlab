function varargout = MOP7(varargin)
%MOP7  MOP7 (n=2, m=3) test problem (heterogeneous WORK-space wrapper).
%
% INPUT SPACE (SOBOL_DIGIT_OSCILLATORY HETEROGENEITY):
%
%   x1   ∈ [-163677     , 163677      ]   (range: 327354      )
%   x2   ∈ [-2.96607e+08, 2.96607e+08 ]   (range: 5.93214e+08 )
%
% Effective contrast ratio (max scale factor / min scale factor): 1812.147183536462
%
% Pareto information:
%   Pareto front: KNOWN (convex)
%   PF expression: f1 = (x1-2)^2/2 + (x2+1)^2/13 + 3, f2 = (x1+x2-3)^2/36 + (-x1+x2+2)^2/8 - 17, f3 = (x1+2*x2-1)^2/175 + (-x1+2*x2)^2/17 - 13, on the Pareto set
%   Ideal point: [3 -17 -13]
%   Nadir point: [4.24519 -16.4766 -12.0531]
%   Pareto set: the minimisers of w1*f1 + w2*f2 + w3*f3, w1 + w2 + w3 = 1, w_i >= 0; the vertices are (2,-1), (2.5,0.5) and (0.5,0.25)
%   (Pareto set given in the original coordinates: x = info.to_working(x_orig) gives the point of this file)
%
% USAGE:
%   F = MOP7(x)            % Evaluate objectives at point x (nD vector)
%   [lb, ub] = MOP7('bounds')  % Get bounds
%   info = MOP7()          % Get complete problem information
%
% Reference:
%   J. F. A. Madeira,
%   MOO_Prob_Matlab: Continuous and mixed-variable MATLAB benchmark suites for multiobjective optimization,
%   2026. Zenodo, doi:10.5281/zenodo.20783713
%
nloc = 2;
mloc = 3;
lb_orig = [-400;-400];
ub_orig = [400;400];
lb_work = [-163677.0896070024;-296606976.9407746];
ub_work = [163677.0896070024;296606976.9407746];
scale_factors = [409.1927240175061;741517.4423519365];
contrast_ratio = 1812.147183536462;

if nargin == 0
    info.name = mfilename;
    info.problem = 'MOP7';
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
    info.pf_expression = 'f1 = (x1-2)^2/2 + (x2+1)^2/13 + 3, f2 = (x1+x2-3)^2/36 + (-x1+x2+2)^2/8 - 17, f3 = (x1+2*x2-1)^2/175 + (-x1+2*x2)^2/17 - 13, on the Pareto set';
    info.pareto_set_known = true;
    info.ps_expression = 'the minimisers of w1*f1 + w2*f2 + w3*f3, w1 + w2 + w3 = 1, w_i >= 0; the vertices are (2,-1), (2.5,0.5) and (0.5,0.25)';
    info.ideal_point = [3;-17;-13];
    info.nadir_point = [4.24519230769231;-16.4765625;-12.0531092436975];
    info.quality_indicators = {'HV','IGD','Purity','Spread'};
    info.reference_point_default = [4.36971153846154;-16.42421875;-11.95842016806725];
    info.pareto_note = 'MOP7: Tri-objective; three strictly convex quadratics. The nadir point has the largest value of each objective at the three vertices. Ref: Huband et al. (2006).';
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
F = MOP7_orig(x_orig);
varargout{1} = F(:);
return
end  % main wrapper function

% -------------------------------------------------------------------------
% Embedded original problem function (verbatim; only renamed to MOP7_orig)
% -------------------------------------------------------------------------
function f = MOP7_orig(x)
% MOP7 function
%
%   As described by Huband et al. in "A review of multiobjective test problems
%   and a scalable test problem toolkit", IEEE Transactions on Evolutionary 
%   Computation 10(5): 477-506, 2006.
%
%   Example MOP7, Van Veldhuizen's test suite.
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
% - Number of objectives: 3
%   Bounds: x1 in [-400,400], x2 in [-400,400]
%
%
%   Input: x is a 2-dimensional vector
%   Output: f is a 3-dimensional vector with the function values

% Objective function 1
f1 = (x(1)-2)^2 / 2 + (x(2)+1)^2 / 13 + 3;

% Objective function 2
f2 = (x(1)+x(2)-3)^2 / 36 + (-x(1)+x(2)+2)^2 / 8 - 17;

% Objective function 3
f3 = (x(1)+2*x(2)-1)^2 / 175 + (-x(1)+2*x(2))^2 / 17 - 13;

% Vector of objective functions
f = [f1; f2; f3];

% This problem has no inequality constraints

end

