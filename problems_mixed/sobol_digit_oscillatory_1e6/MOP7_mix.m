function varargout = MOP7_mix(varargin)
%MOP7_MIX  Self-contained mixed-variable MOO adaptation of MOP7.
%
% Source: MOP7, n=2, m=3, strategy=sobol_digit_oscillatory, kappa=1000000
% Variable pattern: C,K
% D variables: nonuniform sorted finite sets with injected anchors.
% K variables: labels with permuted nonuniform numeric embeddings; labels carry no ordinal information.
%
%   x1   C [-400,400] -> orig [-400,400]
%   x2   K labels {k2_1,...,k2_64}, 64 levels, permuted embedding in [-400,400]
%
% Pareto front of this mixed problem: KNOWN (degenerate). See PB.pf_expression, PB.ps_expression and PB.pareto_note.
% Front of the continuous problem: partly in this problem.
% x1 is the only continuous variable, so there is nothing to scale: this problem is the same in the eight strategies.
%
% Usage:
%   PB = MOP7_mix()
%   F  = PB.func_F(xcell)       % recommended inside benchmark loops
%   F  = MOP7_mix(xcell)              % also valid; PB is memoized persistently
%   PD = MOP7_mix('ProblemData')
%   xo = PB.decode(xcell)       % original coordinates of a point; xcell = PB.encode(xo) is the inverse
%

persistent PB_cached
if isempty(PB_cached)
lb_orig = [-400; -400];
ub_orig = [400; 400];
lb_C_work = [-400; -400];
ub_C_work = [400; 400];
var_types = {'C', 'K'};
K2_labels = { ...
    'k2_1', 'k2_2', 'k2_3', 'k2_4', 'k2_5', 'k2_6', 'k2_7', 'k2_8', 'k2_9', 'k2_10', ...
    'k2_11', 'k2_12', 'k2_13', 'k2_14', 'k2_15', 'k2_16', 'k2_17', 'k2_18', 'k2_19', 'k2_20', ...
    'k2_21', 'k2_22', 'k2_23', 'k2_24', 'k2_25', 'k2_26', 'k2_27', 'k2_28', 'k2_29', 'k2_30', ...
    'k2_31', 'k2_32', 'k2_33', 'k2_34', 'k2_35', 'k2_36', 'k2_37', 'k2_38', 'k2_39', 'k2_40', ...
    'k2_41', 'k2_42', 'k2_43', 'k2_44', 'k2_45', 'k2_46', 'k2_47', 'k2_48', 'k2_49', 'k2_50', ...
    'k2_51', 'k2_52', 'k2_53', 'k2_54', 'k2_55', 'k2_56', 'k2_57', 'k2_58', 'k2_59', 'k2_60', ...
    'k2_61', 'k2_62', 'k2_63', 'k2_64'};
K2_embed  = [ ...
    -328.7443223308718; -162.2320572229672; 283.4669149839741; -387.8656892500539; -285.7511220466622; -146.9375401744227; -399.9615697979063; -398.9294261094328; ...
    59.41024799640928; -370.1763614885322; -304.3667966073567; 203.0091930254245; -61.96700612557487; 369.8617154820937; 400; 0; ...
    -204.819702898822; -385.047711817366; 255.9939784039284; -176.9733268881549; -365.5054820965057; -392.5035665312745; 340.3963554972192; -114.6657373501927; ...
    -360.4335869417363; -97.67715540721997; -3.988746637654401; -217.9368429921679; -312.958034535899; -80.11272695638684; -230.5248121316432; 177.4882113184327; ...
    152.6086668215606; -374.455836222559; 104.755073636584; -398.1710548604687; 128.3658686843939; -275.7123824252627; -335.9547238946782; -397.167071136793; ...
    -378.3538853726126; -191.1672198748524; -400; -295.3002361126669; -131.0839970355919; -23.91027851240756; -381.880896163664; -242.5898922243485; ...
    81.77148439593662; -349.0499449133859; -265.1770952863524; 229.1762518900593; -354.9513987684694; -390.3467696800752; -43.23462252348128; -399.7971641772992; ...
    37.6664540303363; -321.0813498354335; -394.3494771293189; -399.4632603487864; -342.7205320020219; 16.53513279865626; 311.5995572921523; -395.8988281823358; ...
];
ProblemData = { ...
    [-400; 400]; ... % x1 C
    K2_labels; ... % x2 K
};
x_anchor = {0, 'k2_16'};
anchors_set = [0 -400 400; 0 -400 400];

PB = struct();
PB.name = 'MOP7_mix';
PB.problem = 'MOP7';
PB.source = 'MOModels_Matlab';
PB.type = 'MOO_MIXED';
PB.nvar = 2; PB.n = 2; PB.nobj = 3; PB.m = 3;
PB.var_types = var_types;
PB.type_counts = struct('C', 1, 'D', 0, 'K', 1);
PB.ProblemData = ProblemData;
PB.strategy = 'sobol_digit_oscillatory'; PB.kappa = 1000000;
PB.lb_orig = lb_orig; PB.ub_orig = ub_orig;
PB.lb_C_work = lb_C_work; PB.ub_C_work = ub_C_work;
PB.x_anchor = x_anchor;
PB.anchors_set = anchors_set;
PB.K2_labels = K2_labels; PB.K2_embed = K2_embed;
PB.pareto_front_known = true;
PB.pareto_set_known = true;
PB.pf_type = 'degenerate';
PB.pf_expression = 'f1 = (x1-2)^2/2 + (x2+1)^2/13 + 3, f2 = (x1+x2-3)^2/36 + (-x1+x2+2)^2/8 - 17, f3 = (x1+2*x2-1)^2/175 + (-x1+2*x2)^2/17 - 13, with x1 and x2 in the Pareto set (1 arc, one for each row of MIXED_FRONTS.csv)';
PB.ps_expression = 'x2 = v, x1 between from and to, for the row of MIXED_FRONTS.csv (original coordinates)';
PB.ideal_point = [3.076923076923077;-16.97727272727273;-12.99479166666667];
PB.nadir_point = [4.903759556957799;-16.30783005702643;-12.71199944440586];
PB.reference_point_default = [5.08644320496127;-16.2408857900018;-12.68372022217978];
PB.continuous_front = 'part';
PB.pareto_note = 'MOP7_mix: Tri-objective. x2 takes only the values of the file; for each one the points that no other point of the mixed problem dominates form intervals of x1 whose ends are roots of equations of degree 2. The hypervolume is not given. In MIXED_FRONTS.csv, from_included and to_included say which ends of the arcs belong to the set.';
PB.core = @(xh) MOP7_orig(xh);
PB.decode = @(xr) decode(xr, PB);
PB.encode = @(xo) encode(xo, PB);
PB.func_F = @(xr) objective(xr, PB);
PB_cached = PB;
else
    PB = PB_cached;
end

if nargin == 0
    varargout{1} = PB; return
end
arg1 = varargin{1};
if ischar(arg1) || (isstring(arg1) && isscalar(arg1))
    key = lower(char(arg1));
    switch key
        case {'problemdata','bounds','domain'}
            varargout{1} = PB.ProblemData; return
        case 'var_types'
            varargout{1} = PB.var_types; return
        case 'info'
            varargout{1} = PB; return
        otherwise
            error('Unknown string argument: %s', char(arg1));
    end
end
varargout{1} = PB.func_F(arg1);
end

function F = objective(xr, PB)
xh = decode(xr, PB);
F = PB.core(xh);
F = F(:);
end

function xh = decode(xr, PB)
if ~iscell(xr) || numel(xr) ~= 2
    error('MOP7_mix: input must be a cell array with exactly 2 entries.');
end
xh = zeros(2,1);
tmp = check_C(xr{1}, PB.lb_C_work(1), PB.ub_C_work(1), 'x1');
xh(1) = map_C_to_orig(tmp, PB.lb_C_work(1), PB.ub_C_work(1), PB.lb_orig(1), PB.ub_orig(1));
xh(2) = check_K(xr{2}, PB.K2_labels, PB.K2_embed, 'x2');
end

function xr = encode(xo, PB)
% Point in the original coordinates -> cell array for this file (inverse of decode)
if ~isnumeric(xo) || numel(xo) ~= 2, error('MOP7_mix: the point must have 2 numbers.'); end
xr = cell(1, 2);
t = (xo(1) - PB.lb_orig(1))/(PB.ub_orig(1) - PB.lb_orig(1)); if abs(t - 0.5) < 0.5 + 1e-12, t = max(0, min(1, t)); end
xr{1} = PB.lb_C_work(1) + t*(PB.ub_C_work(1) - PB.lb_C_work(1)); if t == 1, xr{1} = PB.ub_C_work(1); end
xr{2} = PB.K2_labels{level_of(xo(2), PB.K2_embed, 'x2')};
end

function k = level_of(v, grid, name)
[d, k] = min(abs(grid(:) - v));
if ~(d <= 1e-10*max(1, max(abs(grid(:))))), error('MOP7_mix: %s=%.16g is not one of its original values.', name, v); end
end

function v = check_C(val, a, b, name)
if ~isnumeric(val) || ~isscalar(val) || ~isreal(val) || ~isfinite(val)
    error('MOP7_mix: %s must be a finite real scalar.', name);
end
if val < a || val > b
    error('MOP7_mix: %s=%g outside [%g,%g].', name, val, a, b);
end
v = double(val);
end

function xorig = map_C_to_orig(xwork, lbw, ubw, lbo, ubo)
if abs(ubw - lbw) <= 1e-14
    t = 0;
else
    t = (xwork - lbw) / (ubw - lbw);
end
t = max(0, min(1, t));
xorig = lbo + t * (ubo - lbo);
end

function v = check_D(val, grid, name)
if ~isnumeric(val) || ~isscalar(val) || ~isreal(val) || ~isfinite(val)
    error('MOP7_mix: %s must be a finite real scalar.', name);
end
grid = grid(:);
[dmin, idx] = min(abs(grid - val));
if dmin > 1e-10 * max(1, max(abs(grid)))
    error('MOP7_mix: %s=%g not in grid.', name, val);
end
v = grid(idx);
end

function v = check_K(label, labels, embed, name)
if isstring(label), label = char(label); end
if ~(ischar(label) && isrow(label))
    error('MOP7_mix: %s must be a char vector or scalar string.', name);
end
idx = find(strcmp(label, labels), 1);
if isempty(idx)
    error('MOP7_mix: %s unknown label ''%s''.', name, label);
end
v = embed(idx);
end


% -------------------------------------------------------------------------
% Embedded original continuous MOO problem (top-level function renamed only)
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

