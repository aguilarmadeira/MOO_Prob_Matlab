function varargout = CAM2_mix(varargin)
%CAM2_MIX  Self-contained mixed-variable MOO adaptation of CAM2.
%
% Source: CAM2, n=2, m=2, strategy=sobol_digit_oscillatory, kappa=1000000
% Variable pattern: C,K
% D variables: nonuniform sorted finite sets with injected anchors.
% K variables: labels with permuted nonuniform numeric embeddings; labels carry no ordinal information.
%
%   x1   C [0.1,1] -> orig [0.1,1]
%   x2   K labels {k2_1,...,k2_128}, 128 levels, permuted embedding in [0,1]
%
% Pareto front of this mixed problem: KNOWN (convex). See PB.pf_expression, PB.ps_expression and PB.pareto_note.
% Front of the continuous problem: not in this problem: none of its points can be reached.
% x1 is the only continuous variable, so there is nothing to scale: this problem is the same in the eight strategies.
%
% Usage:
%   PB = CAM2_mix()
%   F  = PB.func_F(xcell)       % recommended inside benchmark loops
%   F  = CAM2_mix(xcell)              % also valid; PB is memoized persistently
%   PD = CAM2_mix('ProblemData')
%   xo = PB.decode(xcell)       % original coordinates of a point; xcell = PB.encode(xo) is the inverse
%

persistent PB_cached
if isempty(PB_cached)
lb_orig = [0.1; 0];
ub_orig = [1; 1];
lb_C_work = [0.1; 0];
ub_C_work = [1; 1];
var_types = {'C', 'K'};
K2_labels = { ...
    'k2_1', 'k2_2', 'k2_3', 'k2_4', 'k2_5', 'k2_6', 'k2_7', 'k2_8', 'k2_9', 'k2_10', ...
    'k2_11', 'k2_12', 'k2_13', 'k2_14', 'k2_15', 'k2_16', 'k2_17', 'k2_18', 'k2_19', 'k2_20', ...
    'k2_21', 'k2_22', 'k2_23', 'k2_24', 'k2_25', 'k2_26', 'k2_27', 'k2_28', 'k2_29', 'k2_30', ...
    'k2_31', 'k2_32', 'k2_33', 'k2_34', 'k2_35', 'k2_36', 'k2_37', 'k2_38', 'k2_39', 'k2_40', ...
    'k2_41', 'k2_42', 'k2_43', 'k2_44', 'k2_45', 'k2_46', 'k2_47', 'k2_48', 'k2_49', 'k2_50', ...
    'k2_51', 'k2_52', 'k2_53', 'k2_54', 'k2_55', 'k2_56', 'k2_57', 'k2_58', 'k2_59', 'k2_60', ...
    'k2_61', 'k2_62', 'k2_63', 'k2_64', 'k2_65', 'k2_66', 'k2_67', 'k2_68', 'k2_69', 'k2_70', ...
    'k2_71', 'k2_72', 'k2_73', 'k2_74', 'k2_75', 'k2_76', 'k2_77', 'k2_78', 'k2_79', 'k2_80', ...
    'k2_81', 'k2_82', 'k2_83', 'k2_84', 'k2_85', 'k2_86', 'k2_87', 'k2_88', 'k2_89', 'k2_90', ...
    'k2_91', 'k2_92', 'k2_93', 'k2_94', 'k2_95', 'k2_96', 'k2_97', 'k2_98', 'k2_99', 'k2_100', ...
    'k2_101', 'k2_102', 'k2_103', 'k2_104', 'k2_105', 'k2_106', 'k2_107', 'k2_108', 'k2_109', 'k2_110', ...
    'k2_111', 'k2_112', 'k2_113', 'k2_114', 'k2_115', 'k2_116', 'k2_117', 'k2_118', 'k2_119', 'k2_120', ...
    'k2_121', 'k2_122', 'k2_123', 'k2_124', 'k2_125', 'k2_126', 'k2_127', 'k2_128'};
K2_embed  = [ ...
    0.001313067458673577; 0.3009184458239343; 0.2476800955993747; 0.6628147067922188; 0.002819768885789236; 0.005935948049909033; 0.2647560749586353; 0.02022679582148526; ...
    0.1588239151817279; 0.04852852278670809; 0.98120641292901; 1; 0.3814841437908551; 0.07855204454043851; 0.01046838561486165; 0.03389527290204548; ...
    0.9260689800583051; 0.1930647590116448; 0.4493351685572195; 0.03657893170541096; 0.02888193356410233; 0.004210513995309669; 0.1462078609421604; 0.4033827069081269; ...
    0.8213289630391906; 0.392344304655958; 0.6777789596568327; 0.1789003229282205; 0.2561350788607359; 0.9442415653744493; 0.001742019821735241; 0.1067576683841517; ...
    0.9081020651539231; 0.000248779762507156; 0.4612770582003888; 0.3602952125236887; 0.03133012163916762; 0.03938261278388643; 0.2824997721305542; 0.3298276333098924; ...
    0.2312644549925645; 0.2155016482528886; 0.6048955770598221; 0.2393901989913316; 0.510883679390348; 0.08290507237418558; 0.7880356890881737; 0.3200192394931; ...
    0.577088429366962; 0.1401271646471985; 4.713495093057735e-05; 0.0518268970114072; 0.1341966036425291; 0.7082939204206868; 0.04535596130892276; 0.01488282940540067; ...
    0.5908965875695268; 0.006930411596392981; 0.07025372666097272; 0.09202502174740339; 0.723846066632275; 0.06249065098759009; 0.2735440023894555; 0.3398091860930372; ...
    0.0001247274607886592; 0.536801414273082; 0.09679435705146715; 0.7555432571478119; 0.6334690302713526; 0.6190861440133387; 0.0009530295477867769; 0.5500416000410695; ...
    0.5237490303580578; 0.8903401501715295; 0.2078626764609754; 0.1017048495674902; 0.01655838118602057; 0.3708013923617204; 0.1172948905722575; 0.0004250099329530317; ...
    0.8045818730659364; 0.2233019215177326; 0.2003840387797395; 0.1653613733934348; 0.1119539683591992; 0.009194435742011349; 0.1720531680295133; 0.04230780272225402; ...
    0.0133105921698912; 0.002243215874754331; 0.2916242878022032; 0.9626204883293068; 0.01183976436923871; 0.1284150996980055; 0.4146001767139734; 0.1227815627546767; ...
    0.003474609959938; 0.4857109767389856; 0.02654913310923613; 0.02433011175029392; 0.0743353452928798; 0.02222322610092437; 0.6929384571544625; 0.005030120110019865; ...
    0.05880660756776988; 0; 0.310383135565558; 0.01833910131595392; 0.1524397592650008; 0.4982045876932003; 8.930403248391351e-06; 0.4259975345616489; ...
    0.8727825613156305; 0.06630592313396245; 0.08739565985818881; 0.05525247052732445; 0.7395956090646172; 0.6480449734074181; 0.3499647604254517; 0.4734020630672325; ...
    0.8382776500088523; 0.8554286214411897; 0.0006583154848050071; 0.7716897165214555; 0.4375755953637488; 0.5; 0.008015829684846766; 0.5634703518742297; ...
];
ProblemData = { ...
    [0.1; 1]; ... % x1 C
    K2_labels; ... % x2 K
};
x_anchor = {0.5500000000000002, 'k2_126'};
anchors_set = [0.55 0.1 1; 0.5 0 1];

PB = struct();
PB.name = 'CAM2_mix';
PB.problem = 'CAM2';
PB.source = 'MOModels_Matlab';
PB.type = 'MOO_MIXED';
PB.nvar = 2; PB.n = 2; PB.nobj = 2; PB.m = 2;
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
PB.pf_type = 'convex';
PB.pf_expression = 'f2 = 0.7143065633394462/f1, f1 in [0.1,1]';
PB.ps_expression = 'x1 in [0.1,1], x2 = 0.2003840387797395';
PB.ideal_point = [0.1;0.7143065633394462];
PB.nadir_point = [1;7.143065633394462];
PB.reference_point_default = [1.09;7.785941540399964];
PB.continuous_front = 'none';
PB.pareto_note = 'CAM2_mix: No value of x2 is at the global minimum of g, so no point of the continuous front is reached; the front uses the value of x2 with the smallest g (rounded).';
PB.core = @(xh) CAM2_orig(xh);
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
    error('CAM2_mix: input must be a cell array with exactly 2 entries.');
end
xh = zeros(2,1);
tmp = check_C(xr{1}, PB.lb_C_work(1), PB.ub_C_work(1), 'x1');
xh(1) = map_C_to_orig(tmp, PB.lb_C_work(1), PB.ub_C_work(1), PB.lb_orig(1), PB.ub_orig(1));
xh(2) = check_K(xr{2}, PB.K2_labels, PB.K2_embed, 'x2');
end

function xr = encode(xo, PB)
% Point in the original coordinates -> cell array for this file (inverse of decode)
if ~isnumeric(xo) || numel(xo) ~= 2, error('CAM2_mix: the point must have 2 numbers.'); end
xr = cell(1, 2);
t = (xo(1) - PB.lb_orig(1))/(PB.ub_orig(1) - PB.lb_orig(1)); if abs(t - 0.5) < 0.5 + 1e-12, t = max(0, min(1, t)); end
xr{1} = PB.lb_C_work(1) + t*(PB.ub_C_work(1) - PB.lb_C_work(1)); if t == 1, xr{1} = PB.ub_C_work(1); end
xr{2} = PB.K2_labels{level_of(xo(2), PB.K2_embed, 'x2')};
end

function k = level_of(v, grid, name)
[d, k] = min(abs(grid(:) - v));
if ~(d <= 1e-10*max(1, max(abs(grid(:))))), error('CAM2_mix: %s=%.16g is not one of its original values.', name, v); end
end

function v = check_C(val, a, b, name)
if ~isnumeric(val) || ~isscalar(val) || ~isreal(val) || ~isfinite(val)
    error('CAM2_mix: %s must be a finite real scalar.', name);
end
if val < a || val > b
    error('CAM2_mix: %s=%g outside [%g,%g].', name, val, a, b);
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
    error('CAM2_mix: %s must be a finite real scalar.', name);
end
grid = grid(:);
[dmin, idx] = min(abs(grid - val));
if dmin > 1e-10 * max(1, max(abs(grid)))
    error('CAM2_mix: %s=%g not in grid.', name, val);
end
v = grid(idx);
end

function v = check_K(label, labels, embed, name)
if isstring(label), label = char(label); end
if ~(ischar(label) && isrow(label))
    error('CAM2_mix: %s must be a char vector or scalar string.', name);
end
idx = find(strcmp(label, labels), 1);
if isempty(idx)
    error('CAM2_mix: %s unknown label ''%s''.', name, label);
end
v = embed(idx);
end


% -------------------------------------------------------------------------
% Embedded original continuous MOO problem (top-level function renamed only)
% -------------------------------------------------------------------------
function f = CAM2_orig(x)
%###############################################################################
%
%   As described by A. L. Custódio and J. F. A. Madeira in "MultiGLODS: Global
%   and Local Multiobjective Optimization using Direct Search", Journal of
%   Global Optimization 72(2): 323-345, 2018, Section 4.1. Adapted from
%   Section 4.1 of K. Deb, "Multi-objective Genetic Algorithms: Problem
%   Difficulties and Construction of Test Problems", Evolutionary Computation 
%   7(3): 205-230, 1999.
%
%   This file is part of a collection of problems developed for
%   derivative-free multiobjective optimization in
%   J. F. A. Madeira
%   Discrete Direct Multisearch for Multiobjective Optimization, 2021.
%
%   Written by the author in February 24, 2021.
%
%   MATLAB version by J. F. A. Madeira
%   November 7, 2025
%
%###############################################################################
%
% Problem characteristics:
% - Number of variables: 2
% - Number of objectives: 2
%   Bounds: x1 in [0.1,1], x2 in [0,1]
%
%
M = 2; % Number of objectives (fixed)
% Check dimension
n = length(x);
if n ~= 2
    error('CAM2 requires exactly 2 variables, %d provided', n);
end
% Ensure x is a column vector
x = x(:);
% Initialize objectives
f = zeros(M, 1);
% g function
gx = 2 - exp(-((x(2)-0.2)/0.004)^2) - 0.8*exp(-((x(2)-0.6)/0.4)^2) - 1.2*exp(-((x(2)-0.9)/0.002)^2);
% Objective functions
f(1) = x(1);
f(2) = gx/x(1);
end

