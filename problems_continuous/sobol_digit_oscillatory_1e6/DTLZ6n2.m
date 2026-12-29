function varargout = DTLZ6n2(varargin)
%DTLZ6N2  DTLZ6n2 (n=2, m=2) test problem (heterogeneous WORK-space wrapper).
%
% INPUT SPACE (SOBOL_DIGIT_OSCILLATORY HETEROGENEITY):
%
%   x1   ∈ [0           , 195.889     ]   (range: 195.889     )
%   x2   ∈ [0           , 928203      ]   (range: 928203      )
%
% Effective contrast ratio (max scale factor / min scale factor): 4738.420764471227
%
% Pareto information:
%   Pareto front: KNOWN (disconnected)
%   PF expression: f2 = 4 - f1*(1 + sin(3*pi*f1)), f1 in [0,0.251411836088917] U (0.631626530700061,0.859400856644724] (2 segments)
%   Ideal point: [0 2.307]
%   Nadir point: [0.859401 4]
%   Pareto set: x_i = 0 for i = m..n; x_1 in [0,0.251411836088917] U (0.631626530700061,0.859400856644724]
%   (Pareto set given in the original coordinates: x = info.to_working(x_orig) gives the point of this file)
%
% USAGE:
%   F = DTLZ6n2(x)            % Evaluate objectives at point x (nD vector)
%   [lb, ub] = DTLZ6n2('bounds')  % Get bounds
%   info = DTLZ6n2()          % Get complete problem information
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
ub_work = [195.8886483782605;928202.8389997525];
scale_factors = [195.8886483782605;928202.8389997525];
contrast_ratio = 4738.420764471227;

if nargin == 0
    info.name = mfilename;
    info.problem = 'DTLZ6n2';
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
    info.pf_type = 'disconnected';
    info.pf_expression = 'f2 = 4 - f1*(1 + sin(3*pi*f1)), f1 in [0,0.251411836088917] U (0.631626530700061,0.859400856644724] (2 segments)';
    info.pareto_set_known = true;
    info.ps_expression = 'x_i = 0 for i = m..n; x_1 in [0,0.251411836088917] U (0.631626530700061,0.859400856644724]';
    info.ideal_point = [0;2.3070043655015775];
    info.nadir_point = [0.859400856644724;4];
    info.quality_indicators = {'HV','IGD','Purity','Spread'};
    info.reference_point_default = [0.9453409423611796;4.4];
    info.pareto_note = 'DTLZ6n2 (m=2): Disconnected PF (2 segments); limits computed numerically. Numbering of the CEC 2002 paper; this is DTLZ7 in Deb et al. (2001, 2005). Ref: Deb et al. (2002).';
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
F = DTLZ6n2_orig(x_orig);
varargout{1} = F(:);
return
end  % main wrapper function

% -------------------------------------------------------------------------
% Embedded original problem function (verbatim; only renamed to DTLZ6n2_orig)
% -------------------------------------------------------------------------
function f = DTLZ6n2_orig(x)
%###############################################################################
%
%   As described by K. Deb, L. Thiele, M. Laumanns and E. Zitzler in "Scalable
%   Multi-Objective Optimization Test Problems", Congress on Evolutionary 
%   Computation (CEC'2002): 825-830, 2002.
%
%   Example DTLZ6 with M=2 and n=2.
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
% - Number of variables: 2 (fixed)
% - Number of objectives: 2 (fixed)
%   Bounds: x1 in [0,1], x2 in [0,1]
%
%

n = length(x);
if n ~= 2
    error('DTLZ6n2 requires exactly 2 variables, %d provided', n);
end

% Fixed parameters for this problem
M = 2;  % Number of objectives (fixed for DTLZ6n2)
k = n - M + 1;  % k = 2 - 2 + 1 = 1

x = x(:);
f = zeros(M, 1);

% Calculate g(x)
sum_term = 0;
for i = M:n
    sum_term = sum_term + x(i);
end
gx = 1 + (9/k) * sum_term;

% Calculate objectives
f(1) = x(1);
f(2) = (1 + gx) * (2 - (x(1)/(1 + gx)) * (1 + sin(3*pi*x(1))));

end

