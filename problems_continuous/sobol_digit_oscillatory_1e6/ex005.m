function varargout = ex005(varargin)
%EX005  ex005 (n=2, m=2) test problem (heterogeneous WORK-space wrapper).
%
% INPUT SPACE (SOBOL_DIGIT_OSCILLATORY HETEROGENEITY):
%
%   x1   ∈ [-240667     , 481334      ]   (range: 722000      )
%   x2   ∈ [989265      , 1.97853e+06 ]   (range: 989265      )
%
% Effective contrast ratio (max scale factor / min scale factor): 4.110519167837757
%
% Pareto information:
%   Pareto front: KNOWN (mixed)
%   PF expression: f1 = 4*(f2^2-1) for f2 in [-1/2,0]; f1 = 1 - 1/f2^2 for f2 in [-1,-1/2]
%   Ideal point: [-4 -1]
%   Nadir point: [0 0]
%   Pareto set: x1 in [-1,0], x2 = 2; and x1 = -1, x2 in [1,2]
%   (Pareto set given in the original coordinates: x = info.to_working(x_orig) gives the point of this file)
%
% USAGE:
%   F = ex005(x)            % Evaluate objectives at point x (nD vector)
%   [lb, ub] = ex005('bounds')  % Get bounds
%   info = ex005()          % Get complete problem information
%
% Reference:
%   J. F. A. Madeira,
%   MOO_Prob_Matlab: Continuous and mixed-variable MATLAB benchmark suites for multiobjective optimization,
%   2026. Zenodo, doi:10.5281/zenodo.20783713
%
nloc = 2;
mloc = 2;
lb_orig = [-1;1];
ub_orig = [2;2];
lb_work = [-240666.7859992348;989265.4369117625];
ub_work = [481333.5719984697;1978530.873823525];
scale_factors = [240666.7859992349;989265.4369117623];
contrast_ratio = 4.110519167837757;

if nargin == 0
    info.name = mfilename;
    info.problem = 'ex005';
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
    info.pf_expression = 'f1 = 4*(f2^2-1) for f2 in [-1/2,0]; f1 = 1 - 1/f2^2 for f2 in [-1,-1/2]';
    info.pareto_set_known = true;
    info.ps_expression = 'x1 in [-1,0], x2 = 2; and x1 = -1, x2 in [1,2]';
    info.ideal_point = [-4;-1];
    info.nadir_point = [0;0];
    info.quality_indicators = {'HV','IGD','Purity','Spread'};
    info.reference_point_default = [0.4000000000000004;0.1000000000000001];
    info.pareto_note = 'ex005: The two branches are at limits of the box. Ref: Hwang & Masud (1979).';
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
F = ex005_orig(x_orig);
varargout{1} = F(:);
return
end  % main wrapper function

% -------------------------------------------------------------------------
% Embedded original problem function (verbatim; only renamed to ex005_orig)
% -------------------------------------------------------------------------
function f = ex005_orig(x)
%###############################################################################
%
%   ex005.mod
%   Original AMPL coding by Sven Leyffer, Argonne Natl. Lab.
%
%   A simple multi-objective optimization problem (p. 281):
%   C.-L. Hwang & A. S. Md. Masud, Multiple Objective
%   Decision Making - Methods and Applications, No. 164 in 
%   Lecture Notes in Economics and Mathematical Systems,
%   Springer, 1979.
%
%   MATLAB version by J. F. A. Madeira
%   November 7, 2025
%
%###############################################################################
%
% Problem characteristics:
% - Number of variables: 2
% - Number of objectives: 2
%   Bounds: x1 in [-1,2], x2 in [1,2]
%
%

M = 2; % Number of objectives (fixed)

% Check dimension
n = length(x);
if n ~= 2
    error('ex005 requires exactly 2 variables, %d provided', n);
end

% Ensure x is a column vector
x = x(:);

% Initialize objectives
f = zeros(M, 1);

% Objective functions
f(1) = x(1)^2 - x(2)^2;
f(2) = x(1) / x(2);

end

