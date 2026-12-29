function varargout = TKLY1_mix(varargin)
%TKLY1_MIX  Self-contained mixed-variable MOO adaptation of TKLY1.
%
% Source: TKLY1, n=4, m=2, strategy=sobol_digit_oscillatory, kappa=1000000
% Variable pattern: C,K,D,C
% D variables: nonuniform sorted finite sets with injected anchors.
% K variables: labels with permuted nonuniform numeric embeddings; labels carry no ordinal information.
%
%   x1   C [40.3687960589,403.687960589] -> orig [0.1,1]
%   x2   K labels {k2_1,...,k2_63}, 63 levels, permuted embedding in [0,1]
%   x3   D sorted nonuniform grid [0,...,1], 90 values
%   x4   C [0,515.0246954] -> orig [0,1]
%
% Pareto front of this mixed problem: KNOWN (convex). See PB.pf_expression, PB.ps_expression and PB.pareto_note.
% Front of the continuous problem: not in this problem: none of its points can be reached.
%
% Usage:
%   PB = TKLY1_mix()
%   F  = PB.func_F(xcell)       % recommended inside benchmark loops
%   F  = TKLY1_mix(xcell)              % also valid; PB is memoized persistently
%   PD = TKLY1_mix('ProblemData')
%   xo = PB.decode(xcell)       % original coordinates of a point; xcell = PB.encode(xo) is the inverse
%

persistent PB_cached
if isempty(PB_cached)
lb_orig = [0.1; 0; 0; 0];
ub_orig = [1; 1; 1; 1];
lb_C_work = [40.36879605893401; 0; 0; 0];
ub_C_work = [403.6879605893402; 1; 1; 515.0246954001702];
var_types = {'C', 'K', 'D', 'C'};
K2_labels = { ...
    'k2_1', 'k2_2', 'k2_3', 'k2_4', 'k2_5', 'k2_6', 'k2_7', 'k2_8', 'k2_9', 'k2_10', ...
    'k2_11', 'k2_12', 'k2_13', 'k2_14', 'k2_15', 'k2_16', 'k2_17', 'k2_18', 'k2_19', 'k2_20', ...
    'k2_21', 'k2_22', 'k2_23', 'k2_24', 'k2_25', 'k2_26', 'k2_27', 'k2_28', 'k2_29', 'k2_30', ...
    'k2_31', 'k2_32', 'k2_33', 'k2_34', 'k2_35', 'k2_36', 'k2_37', 'k2_38', 'k2_39', 'k2_40', ...
    'k2_41', 'k2_42', 'k2_43', 'k2_44', 'k2_45', 'k2_46', 'k2_47', 'k2_48', 'k2_49', 'k2_50', ...
    'k2_51', 'k2_52', 'k2_53', 'k2_54', 'k2_55', 'k2_56', 'k2_57', 'k2_58', 'k2_59', 'k2_60', ...
    'k2_61', 'k2_62', 'k2_63'};
K2_embed  = [ ...
    0.2712601184413682; 0.3926975955720345; 0.005327153870868961; 0; 4.991831821329056e-05; 0.7832694897002576; 0.05851518568282205; 0.2896970567917954; ...
    0.7178025036295156; 0.0006971896905893409; 0.253526436210631; 0.1359981432792371; 0.5685000893391171; 0.1751261323979728; 0.4155126389721784; 0.6863126949409699; ...
    0.4634148838705524; 0.007339659522025649; 0.5; 0.09255646337018761; 0.3493042939484407; 0.102510163289711; 0.2201371810809295; 0.2044654314016381; ...
    0.01253891462037421; 0.02811688669806416; 0.328711578633453; 0.05139418191939431; 0.5967438551074368; 0.001390605441260009; 0.1614414836785427; 0.6556438169165255; ...
    0.04480612194346305; 0.8520932593630007; 0.1484018176976033; 0.5410518855815795; 0.9617264251588052; 0.5143927089741825; 0.3706305391106876; 0.3088450016353139; ...
    0.03318019751306259; 0.009737376619684391; 0.01942204409173764; 0.003679789248167767; 0.03873895520676977; 0.8172587871785051; 0.4390827431427035; 0.002375680077020078; ...
    0.07440228140466665; 0.6257896382004752; 0.1130618183937028; 0.06618078813635868; 0.7501194041800153; 0.4885159424404966; 1; 0.8877788065561638; ...
    0.02353553043612469; 0.2364881294218178; 0.0002634704630996622; 0.9243212683287452; 0.08319062348127819; 0.01576167577361278; 0.124221274378811; ...
];
D3_vals = [ ...
    0; 0.0003098118235764588; 0.001078827430121143; 0.002238289443985964; 0.003756695307965082; 0.005613632732377983; 0.007794176545126999; 0.01028666176503973; ...
    0.01308157286592364; 0.01617091167543058; 0.01954780454923686; 0.02320624223885893; 0.02714089912715899; 0.03134700276402084; 0.03582023677596817; 0.04055666676063709; ...
    0.04555268250891646; 0.05080495213295527; 0.05631038507223186; 0.06206610184947522; 0.06806940904616274; 0.07431777837510521; 0.08080882901209982; 0.08754031255109841; ...
    0.09451010009404617; 0.1017161710945755; 0.109156603655454; 0.1168295660407971; 0.1247333092108785; 0.1328661602236587; 0.1412265163755432; 0.1498128399763258; ...
    0.1586236536711469; 0.1676575362366707; 0.1769131187903073; 0.1863890813607927; 0.1960841497762124; 0.2059970928319814; 0.2161267197066211; 0.2264718775976312; ...
    0.237031449553485; 0.247804352480932; 0.2587895353094574; 0.2699859772970209; 0.2930086981370075; 0.30483307360991; 0.3168648988821579; 0.3291032834961799; ...
    0.3415473594480685; 0.3541962801708305; 0.3670492195832604; 0.380105371198989; 0.3933639472908039; 0.4068241781058305; 0.4204853111275828; 0.4343466103812798; ...
    0.4484073557791556; 0.4626668425027967; 0.4771243804198029; 0.4917792935323139; 0.5; 0.5066309194551519; 0.5216786089215301; 0.5369217253144439; ...
    0.552359644222025; 0.5679917530152705; 0.5838174504466961; 0.5998361462685718; 0.6160472608695047; 0.6324502249282271; 0.6490444790835408; 0.6658294736194371; ...
    0.6828046681644933; 0.6999695314047052; 0.7173235408089814; 0.734866182366573; 0.7525969503357701; 0.7705153470032353; 0.788620882453395; 0.8069130743473405; ...
    0.8253914477107329; 0.844055534730235; 0.8629048745580268; 0.8819390131239886; 0.9011575029551615; 0.9205599030021185; 0.9401457784719046; 0.9599147006672233; ...
    0.9798662468315663; 1; ...
];
ProblemData = { ...
    [40.36879605893401; 403.6879605893402]; ... % x1 C
    K2_labels; ... % x2 K
    {D3_vals}; ... % x3 D
    [0; 515.0246954001702]; ... % x4 C
};
x_anchor = {222.0283783241371, 'k2_19', 0.5, 257.5123477000851};
anchors_set = [0.55 0.1 1; 0.5 0 1; 0.5 0 1; 0.5 0 1];

PB = struct();
PB.name = 'TKLY1_mix';
PB.problem = 'TKLY1';
PB.source = 'MOModels_Matlab';
PB.type = 'MOO_MIXED';
PB.nvar = 4; PB.n = 4; PB.nobj = 2; PB.m = 2;
PB.var_types = var_types;
PB.type_counts = struct('C', 2, 'D', 1, 'K', 1);
PB.ProblemData = ProblemData;
PB.strategy = 'sobol_digit_oscillatory'; PB.kappa = 1000000;
PB.lb_orig = lb_orig; PB.ub_orig = ub_orig;
PB.lb_C_work = lb_C_work; PB.ub_C_work = ub_C_work;
PB.x_anchor = x_anchor;
PB.anchors_set = anchors_set;
PB.K2_labels = K2_labels; PB.K2_embed = K2_embed;
PB.D3_vals = D3_vals;
PB.pareto_front_known = true;
PB.pareto_set_known = true;
PB.pf_type = 'convex';
PB.pf_expression = 'f2 = 1.364438505132993/f1, f1 in [0.1,1]';
PB.ps_expression = 'x1 in [0.1,1], x2 = 0.8877788065561638, x3 = 0.1017161710945755, x4 = 0.1000011722130127';
PB.ideal_point = [0.1;1.364438505132993];
PB.nadir_point = [1;13.64438505132993];
PB.reference_point_default = [1.09;14.87237970594962];
PB.continuous_front = 'none';
PB.pareto_note = 'TKLY1_mix: The numerator g(x2)*g(x3)*g(x4) is smallest with the values given (rounded); no value of x2 or x3 is at the global minimum of g, so no point of the continuous front is reached.';
PB.core = @(xh) TKLY1_orig(xh);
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
if ~iscell(xr) || numel(xr) ~= 4
    error('TKLY1_mix: input must be a cell array with exactly 4 entries.');
end
xh = zeros(4,1);
tmp = check_C(xr{1}, PB.lb_C_work(1), PB.ub_C_work(1), 'x1');
xh(1) = map_C_to_orig(tmp, PB.lb_C_work(1), PB.ub_C_work(1), PB.lb_orig(1), PB.ub_orig(1));
xh(2) = check_K(xr{2}, PB.K2_labels, PB.K2_embed, 'x2');
xh(3) = check_D(xr{3}, PB.D3_vals, 'x3');
tmp = check_C(xr{4}, PB.lb_C_work(4), PB.ub_C_work(4), 'x4');
xh(4) = map_C_to_orig(tmp, PB.lb_C_work(4), PB.ub_C_work(4), PB.lb_orig(4), PB.ub_orig(4));
end

function xr = encode(xo, PB)
% Point in the original coordinates -> cell array for this file (inverse of decode)
if ~isnumeric(xo) || numel(xo) ~= 4, error('TKLY1_mix: the point must have 4 numbers.'); end
xr = cell(1, 4);
t = (xo(1) - PB.lb_orig(1))/(PB.ub_orig(1) - PB.lb_orig(1)); if abs(t - 0.5) < 0.5 + 1e-12, t = max(0, min(1, t)); end
xr{1} = PB.lb_C_work(1) + t*(PB.ub_C_work(1) - PB.lb_C_work(1)); if t == 1, xr{1} = PB.ub_C_work(1); end
xr{2} = PB.K2_labels{level_of(xo(2), PB.K2_embed, 'x2')};
xr{3} = PB.D3_vals(level_of(xo(3), PB.D3_vals, 'x3'));
t = (xo(4) - PB.lb_orig(4))/(PB.ub_orig(4) - PB.lb_orig(4)); if abs(t - 0.5) < 0.5 + 1e-12, t = max(0, min(1, t)); end
xr{4} = PB.lb_C_work(4) + t*(PB.ub_C_work(4) - PB.lb_C_work(4)); if t == 1, xr{4} = PB.ub_C_work(4); end
end

function k = level_of(v, grid, name)
[d, k] = min(abs(grid(:) - v));
if ~(d <= 1e-10*max(1, max(abs(grid(:))))), error('TKLY1_mix: %s=%.16g is not one of its original values.', name, v); end
end

function v = check_C(val, a, b, name)
if ~isnumeric(val) || ~isscalar(val) || ~isreal(val) || ~isfinite(val)
    error('TKLY1_mix: %s must be a finite real scalar.', name);
end
if val < a || val > b
    error('TKLY1_mix: %s=%g outside [%g,%g].', name, val, a, b);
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
    error('TKLY1_mix: %s must be a finite real scalar.', name);
end
grid = grid(:);
[dmin, idx] = min(abs(grid - val));
if dmin > 1e-10 * max(1, max(abs(grid)))
    error('TKLY1_mix: %s=%g not in grid.', name, val);
end
v = grid(idx);
end

function v = check_K(label, labels, embed, name)
if isstring(label), label = char(label); end
if ~(ischar(label) && isrow(label))
    error('TKLY1_mix: %s must be a char vector or scalar string.', name);
end
idx = find(strcmp(label, labels), 1);
if isempty(idx)
    error('TKLY1_mix: %s unknown label ''%s''.', name, label);
end
v = embed(idx);
end


% -------------------------------------------------------------------------
% Embedded original continuous MOO problem (top-level function renamed only)
% -------------------------------------------------------------------------
function f = TKLY1_orig(x)
% TKLY1 function
%
%   As described by Huband et al. in "A review of multiobjective test problems
%   and a scalable test problem toolkit", IEEE Transactions on Evolutionary 
%   Computation 10(5): 477-506, 2006.
%
%   Example TKLY1, see the previous cited paper for the original reference.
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
% - Number of variables: 4
% - Number of objectives: 2
%   Bounds: x1 in [0.1,1], x2 in [0,1], x3 in [0,1], x4 in [0,1]
%
%
%   Input: x is a 4-dimensional vector
%   Output: f is a 2-dimensional vector with the function values
% Objective function 1
f1 = x(1);
% Objective function 2
prod_term = 1.0;
for i = 2:4
    prod_term = prod_term * (2.0 - exp(-((x(i)-0.1)/0.004)^2) - 0.8*exp(-((x(i)-0.9)/0.4)^2));
end
f2 = prod_term / x(1);
% Vector of objective functions
f = [f1; f2];
% This problem has no inequality constraints
% The bound constraints are handled by the optimization algorithm
end

