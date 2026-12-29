function varargout = DTLZ6(varargin)
%DTLZ6  DTLZ6 (n=22, m=3) test problem (heterogeneous WORK-space wrapper).
%
% INPUT SPACE (SOBOL_DIGIT_OSCILLATORY HETEROGENEITY):
%
%   x1   ∈ [0           , 288.74      ]   (range: 288.74      )
%   x2   ∈ [0           , 557.16      ]   (range: 557.16      )
%   x3   ∈ [0           , 61.6151     ]   (range: 61.6151     )
%   x4   ∈ [0           , 784163      ]   (range: 784163      )
%   x5   ∈ [0           , 469.478     ]   (range: 469.478     )
%   x6   ∈ [0           , 747143      ]   (range: 747143      )
%   x7   ∈ [0           , 243.809     ]   (range: 243.809     )
%   x8   ∈ [0           , 972.69      ]   (range: 972.69      )
%   x9   ∈ [0           , 324774      ]   (range: 324774      )
%   x10  ∈ [0           , 585388      ]   (range: 585388      )
%   x11  ∈ [0           , 82.1619     ]   (range: 82.1619     )
%   x12  ∈ [0           , 828.123     ]   (range: 828.123     )
%   x13  ∈ [0           , 433571      ]   (range: 433571      )
%   x14  ∈ [0           , 663.935     ]   (range: 663.935     )
%   x15  ∈ [0           , 160.708     ]   (range: 160.708     )
%   x16  ∈ [0           , 936.92      ]   (range: 936.92      )
%   x17  ∈ [0           , 267.056     ]   (range: 267.056     )
%   x18  ∈ [0           , 512.533     ]   (range: 512.533     )
%   x19  ∈ [0           , 9.19973     ]   (range: 9.19973     )
%   x20  ∈ [0           , 770.267     ]   (range: 770.267     )
%   x21  ∈ [0           , 459975      ]   (range: 459975      )
%   x22  ∈ [0           , 698143      ]   (range: 698143      )
%
% Effective contrast ratio (max scale factor / min scale factor): 85237.55886826089
%
% Pareto information:
%   Pareto front: KNOWN (disconnected)
%   PF expression: f3 = 6 - sum_{i=1,2} f_i*(1 + sin(3*pi*f_i)), f1 and f2 each in [0,0.251411836088917] U (0.631626530700061,0.859400856644724] (4 regions)
%   Ideal point: [0 0 2.61401]
%   Nadir point: [0.859401 0.859401 6]
%   Pareto set: x_i = 0 for i = m..n; x_1 and x_2 each in [0,0.251411836088917] U (0.631626530700061,0.859400856644724]
%   (Pareto set given in the original coordinates: x = info.to_working(x_orig) gives the point of this file)
%
% USAGE:
%   F = DTLZ6(x)            % Evaluate objectives at point x (nD vector)
%   [lb, ub] = DTLZ6('bounds')  % Get bounds
%   info = DTLZ6()          % Get complete problem information
%
% Reference:
%   J. F. A. Madeira,
%   MOO_Prob_Matlab: Continuous and mixed-variable MATLAB benchmark suites for multiobjective optimization,
%   2026. Zenodo, doi:10.5281/zenodo.20783713
%
nloc = 22;
mloc = 3;
lb_orig = [0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0];
ub_orig = [1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1];
lb_work = [0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0];
ub_work = [288.7398967293441;557.1598260261303;61.61506977326906;784162.6302798687;469.477975687155;747142.9872377615;243.8089207873018;972.6900492654952;324774.07849412;585388.4825893837;82.1618992106245;828.1226845175189;433570.6718588014;663.9353656586962;160.7076918611824;936.9203385279814;267.0555151646753;512.5329751907864;9.199731206425481;770.26673650485;459975.0507382228;698143.1186750901];
scale_factors = [288.7398967293441;557.1598260261303;61.61506977326906;784162.6302798687;469.477975687155;747142.9872377615;243.8089207873018;972.6900492654952;324774.07849412;585388.4825893837;82.1618992106245;828.1226845175189;433570.6718588014;663.9353656586962;160.7076918611824;936.9203385279814;267.0555151646753;512.5329751907864;9.199731206425481;770.26673650485;459975.0507382228;698143.1186750901];
contrast_ratio = 85237.55886826089;

if nargin == 0
    info.name = mfilename;
    info.problem = 'DTLZ6';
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
    info.pf_expression = 'f3 = 6 - sum_{i=1,2} f_i*(1 + sin(3*pi*f_i)), f1 and f2 each in [0,0.251411836088917] U (0.631626530700061,0.859400856644724] (4 regions)';
    info.pareto_set_known = true;
    info.ps_expression = 'x_i = 0 for i = m..n; x_1 and x_2 each in [0,0.251411836088917] U (0.631626530700061,0.859400856644724]';
    info.ideal_point = [0;0;2.614008731003155];
    info.nadir_point = [0.859400856644724;0.859400856644724;6];
    info.quality_indicators = {'HV','IGD','Purity','Spread'};
    info.reference_point_default = [0.9453409423611796;0.9453409423611796;6.6];
    info.pareto_note = 'DTLZ6 (m=3): Disconnected PF (4 regions); limits computed numerically. Numbering of the CEC 2002 paper; this is DTLZ7 in Deb et al. (2001, 2005). Ref: Deb et al. (2002).';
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
    error('Input x must have 22 components.');
end
if any(isnan(x))
    error('Input x contains NaN.');
end
range = ub_work - lb_work;
range(range == 0) = 1;
t = (x - lb_work)./range;
t = max(0, min(1, t));
x_orig = lb_orig + t.*(ub_orig - lb_orig);
F = DTLZ6_orig(x_orig);
varargout{1} = F(:);
return
end  % main wrapper function

% -------------------------------------------------------------------------
% Embedded original problem function (verbatim; only renamed to DTLZ6_orig)
% -------------------------------------------------------------------------
function f = DTLZ6_orig(x)
%###############################################################################
%
%   As described by K. Deb, L. Thiele, M. Laumanns and E. Zitzler in "Scalable
%   Multi-Objective Optimization Test Problems", Congress on Evolutionary 
%   Computation (CEC'2002): 825-830, 2002.
%
%   Example DTLZ6.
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
% - Number of variables: n >= M (default n = 22 for M = 3)
% - Number of objectives: M >= 2 (default M = 3)
%   Bounds: x1 in [0,1], x2 in [0,1], x3 in [0,1], x4 in [0,1], x5 in [0,1], x6 in [0,1], x7 in [0,1], x8 in [0,1], x9 in [0,1], x10 in [0,1], x11 in [0,1], x12 in [0,1], x13 in [0,1], x14 in [0,1], x15 in [0,1], x16 in [0,1], x17 in [0,1], x18 in [0,1], x19 in [0,1], x20 in [0,1], x21 in [0,1], x22 in [0,1]
%
%


% Fixed parameters for DTLZ6
M = 3;  % Number of objectives (fixed)
n = length(x);

% Check minimum dimension
if n < M
    error('DTLZ6 requires n >= M, but n = %d and M = %d', n, M);
end

% Calculate k (number of variables in g function)
k = n - M + 1;

% Ensure x is a column vector
x = x(:);

% Initialize objectives
f = zeros(M, 1);

% Calculate g(x)
sum_term = 0;
for i = M:n
    sum_term = sum_term + x(i);
end
gx = 1 + (9/k) * sum_term;

% Calculate objectives
% f1 to f(M-1)
for i = 1:(M-1)
    f(i) = x(i);
end

% fM
sum_term = 0;
for i = 1:(M-1)
    sum_term = sum_term + (x(i)/(1 + gx)) * (1 + sin(3*pi*x(i)));
end
f(M) = (1 + gx) * (M - sum_term);

end

