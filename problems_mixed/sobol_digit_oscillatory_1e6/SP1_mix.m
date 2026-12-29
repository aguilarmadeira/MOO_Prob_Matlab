function varargout = SP1_mix(varargin)
%SP1_MIX  Self-contained mixed-variable MOO adaptation of SP1.
%
% Source: SP1, n=2, m=2, strategy=sobol_digit_oscillatory, kappa=1000000
% Variable pattern: C,K
% D variables: nonuniform sorted finite sets with injected anchors.
% K variables: labels with permuted nonuniform numeric embeddings; labels carry no ordinal information.
%
%   x1   C [-1,5] -> orig [-1,5]
%   x2   K labels {k2_1,...,k2_119}, 119 levels, permuted embedding in [-1,5]
%
% Pareto front of this mixed problem: KNOWN (disconnected). See PB.pf_expression, PB.ps_expression and PB.pareto_note.
% Front of the continuous problem: partly in this problem.
% x1 is the only continuous variable, so there is nothing to scale: this problem is the same in the eight strategies.
%
% Usage:
%   PB = SP1_mix()
%   F  = PB.func_F(xcell)       % recommended inside benchmark loops
%   F  = SP1_mix(xcell)              % also valid; PB is memoized persistently
%   PD = SP1_mix('ProblemData')
%   xo = PB.decode(xcell)       % original coordinates of a point; xcell = PB.encode(xo) is the inverse
%

persistent PB_cached
if isempty(PB_cached)
lb_orig = [-1; -1];
ub_orig = [5; 5];
lb_C_work = [-1; -1];
ub_C_work = [5; 5];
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
    'k2_111', 'k2_112', 'k2_113', 'k2_114', 'k2_115', 'k2_116', 'k2_117', 'k2_118', 'k2_119'};
K2_embed  = [ ...
    -0.3071911886202977; 2.565915810981761; 0.4342553838405931; -0.2720441760573035; -0.7381850867309321; 3.229361865224154; -0.9503953498248239; 0.1835794982129506; ...
    1.087310483340145; -0.9426264339642447; 5; 0.7727784745072879; 2.74875100405595; -0.9991072590749329; 0.002964814670071148; -0.7757536183470708; ...
    -0.9982193506232366; -0.9250721837943472; -0.9047289963909884; 4.523394664142409; 0.7134432654059444; -0.8258564206021455; -0.6290472708354333; -0.4679423079542098; ...
    -0.1604579420361346; 1.654023227443589; -0.2358784582910619; -0.5527210991232069; -0.93419052213609; 1.887225063704374; 4.640391503315294; 2; ...
    1.730485374053524; 2.936940941001549; 1.432195486229047; -0.8814828391105569; -1; -0.9996626300300616; -0.6753632071060671; -0.5790897617240622; ...
    2.049091440458781; 1.808217334567954; -0.7181176466999648; 3.033057676307696; -0.3413278637709243; 4.293680028736114; 4.180952157972705; 1.360752192114935; ...
    0.8950003614375701; -0.4971566282825447; -0.9875314355210341; -0.868737275895926; 3.130529516282831; -0.03948337183190842; 4.069637157186813; 2.301605797521986; ...
    -0.9999360803434402; 1.578824897835823; -0.9952880851484132; -0.1211869044578713; 4.758821362283296; 0.6552829840336716; 2.842173873542353; -0.9906016762441916; ...
    0.09109261779834643; 1.967514474777624; 0.3818673968674173; 3.959729921086252; -0.4377611436525189; -0.9639967489771433; 0.9579002426217629; -0.7573934633589179; ...
    3.851225316454578; 1.29054828902849; 0.8332952967888227; -0.840936524307742; -0.08086467749689319; 3.329560095417796; 2.476492377439788; -0.9152564950113103; ...
    -0.9969579773507128; -0.1986857693890538; 1.221577556521615; 3.534075531642742; -0.993178659497053; -0.8099737018471928; -0.4066042029870883; -0.6045286151188145; ...
    0.4877839803467052; -0.855226040050537; 2.131961793511694; 0.04648759947697334; 3.431129547639505; -0.6971805029862798; 3.744118181740044; 0.5424601735518988; ...
    2.656666829074732; 4.407825847246435; 1.022001460691962; -0.3744626745761438; -0.9751303643137714; -0.9575132555435802; 1.504884345336579; 1.153833726718754; ...
    2.38839092080458; 4.878689212557561; 0.2804849772124878; -0.6526554934189481; 3.638403326634617; 0.5982908873834907; -0.9698631068458151; -0.9839441081980608; ...
    -0.5254131625725992; 0.3306129674580709; -0.8934756563872829; -0.793276605450731; 2.216131327508073; 0.2314762396041194; -0.9798174109561948; ...
];
ProblemData = { ...
    [-1; 5]; ... % x1 C
    K2_labels; ... % x2 K
};
x_anchor = {2, 'k2_32'};
anchors_set = [2 -1 5; 2 -1 5];

PB = struct();
PB.name = 'SP1_mix';
PB.problem = 'SP1';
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
PB.pf_type = 'disconnected';
PB.pf_expression = 'f1 = (x1-1)^2 + (x1-x2)^2, f2 = (x2-3)^2 + (x1-x2)^2, with x1 and x2 in the Pareto set (27 arcs, one for each row of MIXED_FRONTS.csv)';
PB.ps_expression = 'x2 = v, x1 between from and to, for the 27 rows of MIXED_FRONTS.csv (original coordinates)';
PB.ideal_point = [0.0002420321362899761;0.001092809962864403];
PB.nadir_point = [4.133323515193648;3.912599237572877];
PB.reference_point_default = [4.4;4.4];
PB.continuous_front = 'part';
PB.pareto_note = 'SP1_mix: x2 takes only the values of the file; for each one the points that no other point of the mixed problem dominates form intervals of x1 whose ends are roots of equations of degree 2. In MIXED_FRONTS.csv, from_included and to_included say which ends of the arcs belong to the set.';
PB.core = @(xh) SP1_orig(xh);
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
    error('SP1_mix: input must be a cell array with exactly 2 entries.');
end
xh = zeros(2,1);
tmp = check_C(xr{1}, PB.lb_C_work(1), PB.ub_C_work(1), 'x1');
xh(1) = map_C_to_orig(tmp, PB.lb_C_work(1), PB.ub_C_work(1), PB.lb_orig(1), PB.ub_orig(1));
xh(2) = check_K(xr{2}, PB.K2_labels, PB.K2_embed, 'x2');
end

function xr = encode(xo, PB)
% Point in the original coordinates -> cell array for this file (inverse of decode)
if ~isnumeric(xo) || numel(xo) ~= 2, error('SP1_mix: the point must have 2 numbers.'); end
xr = cell(1, 2);
t = (xo(1) - PB.lb_orig(1))/(PB.ub_orig(1) - PB.lb_orig(1)); if abs(t - 0.5) < 0.5 + 1e-12, t = max(0, min(1, t)); end
xr{1} = PB.lb_C_work(1) + t*(PB.ub_C_work(1) - PB.lb_C_work(1)); if t == 1, xr{1} = PB.ub_C_work(1); end
xr{2} = PB.K2_labels{level_of(xo(2), PB.K2_embed, 'x2')};
end

function k = level_of(v, grid, name)
[d, k] = min(abs(grid(:) - v));
if ~(d <= 1e-10*max(1, max(abs(grid(:))))), error('SP1_mix: %s=%.16g is not one of its original values.', name, v); end
end

function v = check_C(val, a, b, name)
if ~isnumeric(val) || ~isscalar(val) || ~isreal(val) || ~isfinite(val)
    error('SP1_mix: %s must be a finite real scalar.', name);
end
if val < a || val > b
    error('SP1_mix: %s=%g outside [%g,%g].', name, val, a, b);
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
    error('SP1_mix: %s must be a finite real scalar.', name);
end
grid = grid(:);
[dmin, idx] = min(abs(grid - val));
if dmin > 1e-10 * max(1, max(abs(grid)))
    error('SP1_mix: %s=%g not in grid.', name, val);
end
v = grid(idx);
end

function v = check_K(label, labels, embed, name)
if isstring(label), label = char(label); end
if ~(ischar(label) && isrow(label))
    error('SP1_mix: %s must be a char vector or scalar string.', name);
end
idx = find(strcmp(label, labels), 1);
if isempty(idx)
    error('SP1_mix: %s unknown label ''%s''.', name, label);
end
v = embed(idx);
end


% -------------------------------------------------------------------------
% Embedded original continuous MOO problem (top-level function renamed only)
% -------------------------------------------------------------------------
function f = SP1_orig(x)
% SP1 function
%
%   As described by Huband et al. in "A review of multiobjective test problems
%   and a scalable test problem toolkit", IEEE Transactions on Evolutionary 
%   Computation 10(5): 477-506, 2006.
%
%   Example SP1, see the previous cited paper for the original reference.
%
%   In the above paper the variables bounds were not set.
%   We considered -1<=x[i]<=5, i=1,2.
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
%   Bounds: x1 in [-1,5], x2 in [-1,5]
%
%
%   Input: x is a 2-dimensional vector
%   Output: f is a 2-dimensional vector with the function values
% Objective function 1
f1 = (x(1)-1)^2 + (x(1)-x(2))^2;
% Objective function 2
f2 = (x(2)-3)^2 + (x(1)-x(2))^2;
% Vector of objective functions
f = [f1; f2];
% This problem has no inequality constraints
end

